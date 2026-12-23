#!/usr/bin/env python3
#=====================================================================
#
#       Python Scripts for Geodynamics pre- and post- processing
#                  ---------------------------------
#
#                              Authors:
#                             Mike Gurnis
#          (c) California Institute of Technology 2009 - 2026
#
#               Free for non-commercial academic use ONLY.
#      This program is distributed WITHOUT ANY WARRANTY whatsoever.
#
#=====================================================================
#
# Global_Structure_2_Rhea_Mesh.v2.py
#
# Sample the global temperature grids (GRD/temperature_DDDD.grd, made by
# Finalize_combine_grd_files_Rhea2.py) onto the nodes of a Rhea2 mesh
# and write one file per mesh depth, temperature_DDDD.dat, with columns
#
#     node_id  radius  phi  theta  T
#
# radius is non-dimensional (r/R_earth), theta is colatitude and phi is
# longitude-180 deg, both in radians (same convention as the original
# Global_structure_2_Rhea_mesh.py, without the slab code column).
#
# The Rhea2 mesh comes as per-processor files shell_coordinates.NNNN.txt
# (columns: node_id r phi theta; phi in [-pi,pi], theta = colatitude in [0,pi]) with all depths mixed together, either
# in a directory or in a .tgz archive.  The script works in two passes:
#
#   1. split : stream every coordinate file and sort its nodes by depth
#              into binary scratch files, one per mesh depth
#   2. sample: for each depth, sample temperature_DDDD.grd at its nodes
#              with pygmt.grdtrack and write temperature_DDDD.dat
#
# Files and directories are read from directories_files_for_rhea_structure.ini
# (the same file used by Plot_Reprocess_Slab2.0.py and the other scripts).
# The output goes to Rhea_Temperature/, made in the directory the script is
# run from (maps from --plot go to Rhea_Temperature/PDF/).
#
# Usage:
#     Global_Structure_2_Rhea_Mesh.v2.py [--ini FILE] [--depths 0,7,14]
#                                        [--reuse-split] [--keep-split]
#                                        [--plot]
#
# Requires Python 3, numpy, pandas and pygmt.
#
#=====================================================================
#
# Last Update: Mike Gurnis, December 23, 2026
#      with substantial contributions from Claude Code

import argparse
import configparser
import datetime
import glob
import io
import os
import shutil
import sys
import tarfile

import numpy as np
import pandas as pd
import pygmt

#=====================================================================
# Constants
#=====================================================================
EARTH_RADIUS = 6371.0         # km
R2D = 180.0 / np.pi
T_MIN = 0.0                   # non-dimensional temperature bounds
T_MAX = 1.0

# Binary record used for the depth-sorted scratch files
NODE_DTYPE = np.dtype([('n', '<i8'), ('r', '<f8'), ('theta', '<f8'), ('phi', '<f8')])

SPLIT_DONE = 'split_complete.txt'

# Output directory, made in the directory the script is run from
RHEA_TEMPERATURE_DIR = 'Rhea_Temperature'

#=====================================================================
# Configuration
#=====================================================================
def read_config(ini_file):
    '''Read the directories and parameters this script needs from the ini file.'''
    if not os.path.isfile(ini_file):
        sys.exit("Cannot find ini file: %s" % ini_file)

    config = configparser.ConfigParser()
    config.read(ini_file)

    cfg = {}
    cfg['ini_file'] = os.path.abspath(ini_file)
    cfg['rhea_depths'] = config.get('Directories', 'rhea_depths')
    cfg['rhea_mesh_coords'] = config.get('Directories', 'rhea_mesh_coords')
    cfg['temperature_grd_dir'] = config.get('Directories', 'temperature_grd_dir')
    cfg['rhea_temperature_dir'] = os.path.join(os.getcwd(), RHEA_TEMPERATURE_DIR)
    cfg['rhea_mesh_split_dir'] = config.get(
        'Directories', 'rhea_mesh_split_dir',
        fallback=os.path.join(cfg['rhea_temperature_dir'], 'mesh_split'))

    cfg['depth_tolerance_km'] = config.getfloat('Parameters', 'depth_tolerance_km', fallback=0.5)
    cfg['grdtrack_interpolation'] = config.get('Parameters', 'grdtrack_interpolation', fallback='c')

    return cfg

#=====================================================================
def read_rhea_depths(rhea_depths_file):
    '''Return the mesh depths (km, floats) listed one per line in rhea_depths.'''
    depths = np.loadtxt(rhea_depths_file, ndmin=1)
    depths = np.sort(depths)
    return depths

#=====================================================================
def depth_id(depth):
    '''Integer depth label used in file names, as in Finalize_combine_grd_files_Rhea2.py.'''
    return int(depth)

#=====================================================================
# Pass 1: split the per-processor coordinate files by depth
#=====================================================================
def iter_coordinate_files(mesh_coords):
    '''Yield (name, file object) for each shell_coordinates file, from a directory or a tar archive.'''
    if os.path.isdir(mesh_coords):
        files = sorted(glob.glob(os.path.join(mesh_coords, 'shell_coordinates.*.txt')))
        if not files:
            sys.exit("No shell_coordinates.*.txt files in %s" % mesh_coords)
        for f in files:
            with open(f, 'rb') as fh:
                yield os.path.basename(f), fh
    elif tarfile.is_tarfile(mesh_coords):
        # Stream the archive so that it is read only once, without seeking
        with tarfile.open(mesh_coords, 'r|*') as tar:
            for member in tar:
                name = os.path.basename(member.name)
                if not (member.isfile() and name.startswith('shell_coordinates.')):
                    continue
                # Read the member into memory: in Python < 3.11 a streamed tar
                # member has no seekable(), which pandas needs
                fh = io.BytesIO(tar.extractfile(member).read())
                yield name, fh
    else:
        sys.exit("rhea_mesh_coords is neither a directory nor a tar archive: %s" % mesh_coords)

#=====================================================================
def split_mesh_by_depth(cfg, log):
    '''Read every coordinate file once and append its nodes to one scratch file per mesh depth.

    The mesh depths are taken from the node radii themselves (rounded to 1 m), since the
    mesh can have nodes at depths that are not in rhea_depths (e.g. next to refinement
    boundaries).  Returns a dict {depth_km: node count}.'''
    split_dir = cfg['rhea_mesh_split_dir']
    if os.path.isdir(split_dir):
        shutil.rmtree(split_dir)
    os.makedirs(split_dir)

    handles = {}
    counts = {}
    nfiles = 0
    try:
        for name, fh in iter_coordinate_files(cfg['rhea_mesh_coords']):
            df = pd.read_csv(fh, sep=r'\s+', header=None, names=['n', 'r', 'phi', 'theta'],
                             dtype={'n': np.int64, 'r': np.float64,
                                    'theta': np.float64, 'phi': np.float64})

            node_depth = np.round((1.0 - df['r'].to_numpy()) * EARTH_RADIUS, 3)

            rec = np.empty(len(df), dtype=NODE_DTYPE)
            rec['n'] = df['n'].to_numpy()
            rec['r'] = df['r'].to_numpy()
            rec['theta'] = df['theta'].to_numpy()
            rec['phi'] = df['phi'].to_numpy()

            order = np.argsort(node_depth, kind='stable')
            node_depth = node_depth[order]
            rec = rec[order]
            present, starts = np.unique(node_depth, return_index=True)
            ends = np.append(starts[1:], len(rec))
            for d, s, e in zip(present, starts, ends):
                d = float(d)
                if d not in handles:
                    handles[d] = open(split_node_file(split_dir, d), 'wb')
                    counts[d] = 0
                rec[s:e].tofile(handles[d])
                counts[d] += int(e - s)

            nfiles += 1
            print("  split %-28s %9d nodes, %3d depths" % (name, len(df), len(present)))
    finally:
        for h in handles.values():
            h.close()

    with open(os.path.join(split_dir, SPLIT_DONE), 'w') as f:
        for d in sorted(counts):
            f.write("%.3f %d\n" % (d, counts[d]))

    msg = ("Split %d coordinate files, %d nodes, into %d mesh depths"
           % (nfiles, sum(counts.values()), len(counts)))
    print(msg)
    log.write(msg + "\n")
    return counts

#=====================================================================
def split_node_file(split_dir, depth):
    return os.path.join(split_dir, 'nodes_%09.3f.bin' % depth)

#=====================================================================
def read_split_counts(split_dir):
    counts = {}
    with open(os.path.join(split_dir, SPLIT_DONE)) as f:
        for line in f:
            d, c = line.split()
            counts[float(d)] = int(c)
    return counts

#=====================================================================
# Pass 2: sample the temperature grids at the nodes of each depth
#=====================================================================
def grids_for_depth(depth, grid_depths, tol):
    '''Return [(grid depth, weight), ...] giving T at depth from the grids.

    One grid if depth is within tol of a grid depth, otherwise the two grids that
    bracket it, weighted for linear interpolation in depth.'''
    i = int(np.argmin(np.abs(grid_depths - depth)))
    if abs(grid_depths[i] - depth) <= tol:
        return [(grid_depths[i], 1.0)]
    j = int(np.searchsorted(grid_depths, depth))
    if j == 0 or j == len(grid_depths):
        sys.exit("Mesh depth %.3f km is outside the depths in rhea_depths (%.3f to %.3f km)"
                 % (depth, grid_depths[0], grid_depths[-1]))
    d0, d1 = grid_depths[j - 1], grid_depths[j]
    w1 = (depth - d0) / (d1 - d0)
    return [(d0, 1.0 - w1), (d1, w1)]

#=====================================================================
def sample_grid(cfg, grid_depth, lon, lat):
    '''Sample temperature_DDDD.grd at (lon, lat) with pygmt.grdtrack.'''
    gid = depth_id(grid_depth)
    grd_file = os.path.join(cfg['temperature_grd_dir'], 'temperature_%04d.grd' % gid)
    if not os.path.isfile(grd_file):
        sys.exit("Missing temperature grid %s" % grd_file)

    # no_skip keeps one output row per input point, in input order.
    # A DataFrame with newcolname works in both old (v0.5) and current pygmt.
    points = pd.DataFrame({'lon': lon, 'lat': lat})
    result = pygmt.grdtrack(points=points, grid=grd_file, newcolname='T', no_skip=True,
                            interpolation=cfg['grdtrack_interpolation'])
    if len(result) != len(lon):
        sys.exit("grdtrack returned %d rows for %d nodes from %s"
                 % (len(result), len(lon), grd_file))
    temp = result['T'].to_numpy(dtype=np.float64)

    n_nan = int(np.isnan(temp).sum())
    if n_nan:
        sys.exit("%d nodes sampled as NaN from %s" % (n_nan, grd_file))
    return temp

#=====================================================================
def sample_depth(cfg, depth, grid_depths, log, plot):
    '''Sample the temperature grids at the nodes of one mesh depth and write temperature_DDDD.dat.'''
    did = depth_id(depth)
    out_file = os.path.join(cfg['rhea_temperature_dir'], 'temperature_%04d.dat' % did)
    nodes = np.fromfile(split_node_file(cfg['rhea_mesh_split_dir'], depth), dtype=NODE_DTYPE)

    lon = np.mod(180.0 + nodes['phi'] * R2D, 360.0)
    lat = 90.0 - nodes['theta'] * R2D

    sources = grids_for_depth(depth, grid_depths, cfg['depth_tolerance_km'])
    temp = np.zeros(len(nodes))
    for gd, w in sources:
        temp += w * sample_grid(cfg, gd, lon, lat)

    # Bicubic interpolation can overshoot slightly; keep T within [0, 1]
    n_clip = int(((temp < T_MIN) | (temp > T_MAX)).sum())
    temp = np.clip(temp, T_MIN, T_MAX)

    out = pd.DataFrame({'n': nodes['n'], 'r': nodes['r'],
                        'phi': nodes['phi'], 'theta': nodes['theta'], 'T': temp})
    out.to_csv(out_file, sep=' ', header=False, index=False, float_format='%.6f')

    if len(sources) == 1:
        how = "grid %04d" % depth_id(sources[0][0])
    else:
        how = "interpolated %.2f*%04d + %.2f*%04d" % (sources[0][1], depth_id(sources[0][0]),
                                                     sources[1][1], depth_id(sources[1][0]))
    msg = ("depth %8.3f km (%04d): %9d nodes  T min %.4f max %.4f mean %.4f  clipped %d  [%s]"
           % (depth, did, len(nodes), temp.min(), temp.max(), temp.mean(), n_clip, how))
    print(msg)
    log.write(msg + "\n")

    if plot:
        plot_depth(cfg, did, lon, lat, temp)

#=====================================================================
def plot_depth(cfg, did, lon, lat, temp, max_points=200000):
    '''Map of the sampled node temperatures, to check the result.'''
    pdf_dir = os.path.join(cfg['rhea_temperature_dir'], 'PDF')
    os.makedirs(pdf_dir, exist_ok=True)

    step = max(1, len(lon) // max_points)
    fig = pygmt.Figure()
    # Same temperature color table as the other scripts' temp.cpt:
    #   gmt makecpt -Cpolar -T0.0/1.0/0.1 -D
    pygmt.makecpt(cmap='polar', series=[T_MIN, T_MAX, 0.1], background=True)
    fig.coast(region='g', projection='H180/7i', frame='a90', shorelines='0.25p,gray40')
    # Title via text: older pygmt (v0.5) cannot pass a frame title containing spaces
    fig.text(text='Rhea mesh T, %d km' % did, position='TC', justify='CB',
             offset='0/0.4c', no_clip=True, font='14p')
    # pygmt renamed plot's 'color' argument to 'fill' in v0.8
    major, minor = (int(v) for v in pygmt.__version__.lstrip('v').split('.')[:2])
    fill_key = 'fill' if (major, minor) >= (0, 8) else 'color'
    fig.plot(x=lon[::step], y=lat[::step], cmap=True, style='c0.03c', **{fill_key: temp[::step]})
    fig.colorbar(frame='a0.2+lT')
    fig.savefig(os.path.join(pdf_dir, 'rhea_mesh_temperature_%04d.png' % did), dpi=200)

#=====================================================================
def parse_args():
    p = argparse.ArgumentParser(
        description='Sample global temperature grids onto a Rhea2 mesh, one file per depth.')
    p.add_argument('--ini', default='directories_files_for_rhea_structure.ini',
                   help='ini file with Directories/Parameters (default: %(default)s in the current directory)')
    p.add_argument('--depths', default=None,
                   help='comma-separated integer depth labels to sample (e.g. 0,7,125); default all')
    p.add_argument('--reuse-split', action='store_true',
                   help='reuse the depth-sorted mesh from an earlier run instead of re-reading the coordinate files')
    p.add_argument('--keep-split', action='store_true',
                   help='keep the depth-sorted mesh scratch files (about 32 bytes per node) after the run; '
                        'always kept when --depths is given')
    p.add_argument('--plot', action='store_true',
                   help='write a map of the sampled temperatures for each depth to PDF/')
    return p.parse_args()


#=====================================================================
# Main
#=====================================================================
def main():
    args = parse_args()
    cfg = read_config(args.ini)
    os.makedirs(cfg['rhea_temperature_dir'], exist_ok=True)

    current_date = datetime.date.today().strftime("%Y-%m-%d")
    log = open("Params_Global_Structure_2_Rhea_Mesh_v2_" + current_date + ".dat", "w")
    log.write("==== Global_Structure_2_Rhea_Mesh.v2.py ====\n\n")
    log.write("Current Date: %s\n\n" % current_date)
    log.write("   = Directories =\n\n")
    for key in ('ini_file', 'rhea_depths', 'rhea_mesh_coords', 'temperature_grd_dir',
                'rhea_temperature_dir', 'rhea_mesh_split_dir'):
        log.write("%s=%s\n" % (key, cfg[key]))
    log.write("\n   = Parameters =\n\n")
    log.write("depth_tolerance_km=%g\n" % cfg['depth_tolerance_km'])
    log.write("grdtrack_interpolation=%s\n" % cfg['grdtrack_interpolation'])
    log.write("pygmt=%s\n\n" % pygmt.__version__)

    # Depths at which temperature grids exist
    grid_depths = read_rhea_depths(cfg['rhea_depths'])

    # Pass 1
    split_done = os.path.isfile(os.path.join(cfg['rhea_mesh_split_dir'], SPLIT_DONE))
    if args.reuse_split:
        if not split_done:
            sys.exit("--reuse-split given but no completed split found in %s" % cfg['rhea_mesh_split_dir'])
        print("Reusing depth-sorted mesh in %s" % cfg['rhea_mesh_split_dir'])
        log.write("Reused depth-sorted mesh\n")
        counts = read_split_counts(cfg['rhea_mesh_split_dir'])
    else:
        print("Splitting mesh %s by depth ..." % cfg['rhea_mesh_coords'])
        counts = split_mesh_by_depth(cfg, log)
    mesh_depths = sorted(counts)

    # Output files are named by the integer depth: it must be unique
    labels = [depth_id(d) for d in mesh_depths]
    if len(set(labels)) != len(labels):
        sys.exit("Two mesh depths share an integer depth label; file names would collide")

    # Pass 2
    if args.depths:
        wanted = {int(s) for s in args.depths.split(',')}
        todo = [d for d in mesh_depths if depth_id(d) in wanted]
        missing = wanted - {depth_id(d) for d in todo}
        if missing:
            sys.exit("Depths not in the mesh: %s" % sorted(missing))
    else:
        todo = mesh_depths

    log.write("\n   = Results =\n\n")
    for d in todo:
        sample_depth(cfg, d, grid_depths, log, args.plot)

    log.close()

    # Keep the split when only some depths were sampled, so the rest can follow with --reuse-split
    if not args.keep_split and not args.depths:
        shutil.rmtree(cfg['rhea_mesh_split_dir'])

    print("\n \n Done! \n \n")

#=====================================================================
if __name__ == '__main__':
    main()

# EOF
