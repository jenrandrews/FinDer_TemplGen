#!/usr/bin/env python

# stdlib imports
import copy
import os
import sys
import logging
import ast
from math import log10, sqrt, exp, floor, sin, cos, tan, radians, ceil, atan, degrees, prod
import numpy as np

# openquake imports
from openquake.hazardlib import imt, const
from openquake.hazardlib.gsim.base import RuptureContext
from openquake.hazardlib.gsim.base import DistancesContext
from openquake.hazardlib.gsim.base import SitesContext
from openquake.hazardlib.geo import geodetic, Point, Line, Mesh, RectangularMesh
from openquake.hazardlib.geo import utils
from openquake.hazardlib.geo.surface import SimpleFaultSurface, ComplexFaultSurface

# shakemap imports
try:
    from esi_shakelib.conversions.imc.boore_kishida_2017 import BooreKishida2017
    from esi_shakelib.multigmpe import MultiGMPE, set_sites_depth_parameters
    import esi_shakelib.sites as sites
    from esi_shakelib.sites import Sites
except:
    from shakelib.conversions.imc.boore_kishida_2017 import BooreKishida2017
    from shakelib.multigmpe import MultiGMPE, set_sites_depth_parameters
    import shakelib.sites as sites
    from shakelib.sites import Sites

# local imports
import Leonard2014_Interplate_Ext
import WC1994_Ext
import Blaser_2010
import Skarlatoudis_2016
import Strasser2010_Interface_Ext
import Strasser2010_Intraslab_Ext
import NZNSHMcrustal_2022

logger = logging.getLogger(__name__)

# --------------------------------------------------------------------------
# File Read Functions
# --------------------------------------------------------------------------

def rdConfig(fname):
    '''
    Reads a configuration file into a python dictionary.
    Configuration file format expected (json).
    Lines beginning with # are ignored.
    Args:
    - fname: filename
    Return:
    - Dictionary with contents of configuration file
    '''
    with open(fname) as fin:
        lines = [l.strip() for l in fin if not l.lstrip().startswith('#')]
    return ast.literal_eval(''.join(lines))

def rdPoints(calcconf):
    '''
    Read points file
    '''
    if not os.path.isfile(calcconf['points']['points_file']):
        logging.warning(f'Specified points file {calcconf["points"]["points_file"]} is not found')
        return None, None, None
    lats = []
    lons = []
    lvs30 = []
    # Expects a file with space separated fields: lat lon vs30 name
    with open(calcconf['points']['points_file'], 'r') as fin:
        for l in fin:
            fs = l.split()
            lons.append(float(fs[1]))
            lats.append(float(fs[0]))
            lvs30.append(float(fs[2]))
    return lats, lons, lvs30

# --------------------------------------------------------------------------
# Sites Context
# --------------------------------------------------------------------------

def createSiteContext(shape, vs30):
    '''
    Args:
    - shape: shape of the sites array
    - vs30: float or array of shape
    Return:
    - sctx: SitesContext for the list of points
    '''
    sctx = SitesContext()
    sctx.sids = np.arange(prod(shape)).reshape(shape)
    # Vs30 single value
    if isinstance(vs30, float):
        sctx.vs30 = np.ones(shape) * vs30
    else:
        if isinstance(vs30, list):
            vs30 = np.array(vs30)
        if vs30.shape != shape:
            logging.critical('sites shape and vs30 array are different sizes')
            return None
        sctx.vs30 = vs30
    sctx.vs30measured = np.full(shape, False, dtype="bool")
    sctx.z1pt0_ask14_cal = sites.Sites._z1pt0_from_vs30_ask14_cal(sctx.vs30)
    sctx.z1pt0_cy14_cal = sites.Sites._z1pt0_from_vs30_cy14_cal(sctx.vs30)
    sctx.z2pt5_cb14_cal = sites.Sites._z2pt5_from_vs30_cb14_cal(sctx.vs30) / 1000.0
    sctx.backarc = np.zeros(shape, dtype=np.int16) # forearc/backarc is unknown
    return sctx

# --------------------------------------------------------------------------
# Rupture Context
# --------------------------------------------------------------------------

class CurvedFaultSurface(SimpleFaultSurface):
    '''
    SimpleFaultSurface with PlanarSurface-style corner attributes, so existing
    code that reads faultplane.top_left.depth etc. keeps working.
    Mesh rows run down-dip (row 0 = top edge), columns run along strike.
    '''
    def _corner(self, row, col):
        m = self.mesh
        return Point(m.lons[row, col], m.lats[row, col], m.depths[row, col])

    @property
    def top_left(self):
        return self._corner(0, 0)

    @property
    def top_right(self):
        return self._corner(0, -1)

    @property
    def bottom_left(self):
        return self._corner(-1, 0)

    @property
    def bottom_right(self):
        return self._corner(-1, -1)

def build_curved_surface(clon, clat, strike, dip, flen, width, ztor, maxz, spacing):
    '''
    Build a rectangular fault surface centred (in surface projection) on clon, clat.
    Along strike: n_s points on the great circle through the centroid, so every
    row stays at a constant depth below the curved surface.
    Down dip: n_d points between the top edge (offset -xcorr, depth ztor) and
    the bottom edge (offset +xcorr, depth maxz). End points are exact, so the
    spacing is at most `spacing` in each direction.
    '''
    n_s = max(2, ceil(flen / spacing) + 1)
    n_d = max(2, ceil(width / spacing) + 1)
    # Ends of the centre line (surface projection of the mid-depth line)
    e1_lon, e1_lat = geodetic.point_at(clon, clat, strike + 180., flen / 2.)
    e2_lon, e2_lat = geodetic.point_at(clon, clat, strike, flen / 2.)
    c_lons, c_lats, _ = geodetic.npoints_between(e1_lon, e1_lat, 0., e2_lon, e2_lat, 0., n_s)
    xcorr = cos(radians(dip)) * 0.5 * width    # horizontal half-width
    lons = np.empty((n_d, n_s))
    lats = np.empty((n_d, n_s))
    depths = np.empty((n_d, n_s))
    for j, (lo, la) in enumerate(zip(c_lons, c_lats)):
        # Top edge is up-dip (strike - 90), bottom edge down-dip (strike + 90),
        # matching OpenQuake's convention that the fault dips to the right of strike.
        t_lon, t_lat = geodetic.point_at(lo, la, strike - 90., xcorr)
        b_lon, b_lat = geodetic.point_at(lo, la, strike + 90., xcorr)
        lons[:, j], lats[:, j], depths[:, j] = geodetic.npoints_between(
            t_lon, t_lat, ztor, b_lon, b_lat, maxz, n_d)
    return CurvedFaultSurface(RectangularMesh(lons, lats, depths))

def setFaultMeshSpacing(evconf, flen):
    '''
    Set the fault mesh spacing based on configuration parameter, or fault
    length if parameter not set, or too large.
    Args:
    - evconf: event configuration
    - flen: fault length computed from fault description
    Return:
    - fmesh: fault mesh spacing
    '''
    if 'fault_mesh_spacing' in evconf['evmech']:
        fmesh = evconf['evmech']['fault_mesh_spacing']
    else:
        fmesh = 1.
    logging.info(f'Fault mesh spacing set to: {fmesh} km')
    if flen/fmesh < 3.:
        fmesh = flen/3.
        logging.warning(f'Resetting fault mesh spacing to finer value: {fmesh} km')
    return fmesh

def getScalingRelation(conf):
    '''
    Returns the ScalingRelation class using configuration file input.
    Allowing for extension to other scaling relations. However, all will require an Ext class to
    provide length and width rather than area.
    Args:
    - conf: configuration dictionary
    Return:
    - ScalingRelation class object
    '''
    if conf['scaling_relation']['scalrel'] == 'Leonard2014_Interplate':
        return Leonard2014_Interplate_Ext.Leonard2014_Interplate_Ext()
    elif conf ['scaling_relation']['scalrel'] == 'WC1994':
        return WC1994_Ext.WC1994_Ext()
    elif conf['scaling_relation']['scalrel'] == 'Strasser2010_Interface':
        return Strasser2010_Interface_Ext.Strasser2010_Interface_Ext()
    elif conf['scaling_relation']['scalrel'] == 'Strasser2010_Intraslab':
        return Strasser2010_Intraslab_Ext.Strasser2010_Intraslab_Ext()
    elif conf['scaling_relation']['scalrel'] == 'Blaser2010':
        return Blaser_2010.Blaser2010_Interface()
    elif conf['scaling_relation']['scalrel'] == 'Skarlatoudis2016':
        return Skarlatoudis_2016.Skarlatoudis_2016()
    elif conf['scaling_relation']['scalrel'] == 'NZNSHMcrustal_2022':
        return NZNSHMcrustal_2022.NZNSHMcrustal_2022()
    else:
        return Leonard2014_Interplate_Ext.Leonard2014_Interplate_Ext()

def getKaklamanosCentroidDepth(rctx):
    '''
    Centroid using Kaklamanos et al. (2010)
    Args:
    - rctx: rupture context
    Return:
    - centroid depth
    '''
    if rctx.rake is None:
        return 7.08 + (0.61 * rctx.mag) # Kaklamanos eq.4 general
    if (-45 <= rctx.rake <= 45) or (rctx.rake >= 135) or (rctx.rake <= -135):
        return 5.63 + (0.68 * rctx.mag) # Kaklamanos eq.4 SS
    else:
        return 11.24 - (0.2 * rctx.mag) # Kaklamanos eq.4 non-SS

def createRuptures(evconf, calcconf):
    '''
    Create rupture based on geometry or basic fault parameters
    Args:
    - evconf
    - calcconf
    Return:
    - rups: dictionary of ruptures
    '''
    # Single fixed event rupture
    l_flen = []
    if 'geometry' in evconf['evmech'] and os.path.isfile(evconf['evmech']['geometry']) \
            and evconf['evmech']['geometry'].split('.')[-1] == 'json':
        logger.info('Computing for single 3D fault geometry, so ensure no magnitude loop')
        if 'magrange' not in calcconf:
            calcconf['magrange'] = {}
        calcconf['magrange']['magstep'] = 10.
        calcconf['magrange']['magmax'] = calcconf['magrange']['magmin'] = 0.
        evconf, l_rctx, l_faultplane = importRuptureContext(evconf)
        l_mag = [evconf['mag']]
    elif 'magrange' in calcconf:
        l_mag = np.arange(calcconf['magrange']['magmin'], calcconf['magrange']['magmax'] + \
            calcconf['magrange']['magstep']/2, calcconf['magrange']['magstep'])
    elif 'flenrange' in calcconf:
        l_flen = np.arange(calcconf['flenrange']['flenmin'], calcconf['flenrange']['flenmax'] + \
            calcconf['flenrange']['flenstep']/2, calcconf['flenrange']['flenstep'])
        scalrel = getScalingRelation(calcconf)
        l_mag = [scalrel.get_median_mag_from_length(flen, evconf['evmech']['rake']) for flen in l_flen]
    rups = {}
    for i, mag in enumerate(l_mag):
        if 'geometry' in evconf['evmech'] and os.path.isfile(evconf['evmech']['geometry']):
            if evconf['evmech']['geometry'].split('.')[-1] == 'geojson':
                evconf['mag'] = mag
                l_rctx, l_faultplane = createSubFaultRuptureContexts(evconf, calcconf)
                if l_rctx is None:
                    return rups
        else:
            evconf['mag'] = mag
            if len(l_flen) > 0:
                l_rctx, l_faultplane = createRuptureContext(evconf, calcconf, l_flen[i])
            else:
                l_rctx, l_faultplane = createRuptureContext(evconf, calcconf)
        rups[mag] = {}
        for rctx, faultplane in zip(l_rctx, l_faultplane):
            centroid = faultplane.get_middle_point()
            rups[mag][(centroid.latitude, centroid.longitude)] = [rctx, faultplane]
    return rups

def adjustRCTXparams(rctx, seismogenic_depth, centroid_depth, min_ztor=0.1):
    '''
    Place the rupture in depth so that it lies within [min_ztor, seismogenic_depth],
    centred on centroid_depth where possible, narrowing the rupture if it is too wide.
    The returned depths are consistent with the width: maxz - ztor == width * sin(dip).
    Args:
    - rctx: rupture context (dip, width set); ztor and possibly width are modified
    - seismogenic_depth: maximum depth of rupture (km)
    - centroid_depth: requested centroid depth (km)
    - min_ztor: shallowest allowed top of rupture (km)
    Return:
    - rctx: modified rupture context
    - maxz: depth of the bottom edge (km)
    - centroid_depth: centroid depth actually used (km)
    '''
    if not 0. < rctx.dip <= 90.:
        raise ValueError(f'dip must be in (0, 90], got {rctx.dip}')
    sindip = sin(radians(rctx.dip))
    maxfwidth = (seismogenic_depth - min_ztor) / sindip
    if rctx.width > maxfwidth:
        rctx.width = maxfwidth
        logger.info(f'N.B. width capped at {maxfwidth:.2f} km (seismogenic depth {seismogenic_depth})')
    vext = rctx.width * sindip                     # vertical extent of rupture
    if centroid_depth - vext / 2. < min_ztor:      # too shallow (includes too wide)
        rctx.ztor = min_ztor
        reason = 'too shallow'
    elif centroid_depth + vext / 2. > seismogenic_depth:
        rctx.ztor = seismogenic_depth - vext       # too deep
        reason = 'too deep'
    else:
        rctx.ztor = centroid_depth - vext / 2.
        reason = None
    maxz = rctx.ztor + vext
    new_centroid = (rctx.ztor + maxz) / 2.
    if reason:
        logger.info(f'N.B. new centroid depth ({reason}): {new_centroid:.2f} (requested {centroid_depth:.2f})')
    return rctx, maxz, new_centroid

def importRuptureContext(evconf):
    '''
    Creates RuptureContext based on configuration file input for a fault mesh
    Args:
    - evconf: event configuration
    Return:
    - rctx: RuptureContext for rupture
    - faultplane: ComplexFaultSurface for rupture
    '''
    from json import JSONDecoder
    if not os.path.isfile(evconf['evmech']['geometry']):
        logging.warning(f'Specified geometry file {evconf["evmech"]["geometry"]} is not found')
        return None, None, None
    with open(evconf['evmech']['geometry'], 'r') as fin:
        rup = JSONDecoder().decode(fin.read())
    evconf['mag'] = rup['metadata']['mag']
    if 'evloc' not in evconf:
        evconf['evloc'] = {}
    evconf['evloc']['centroid_lat'] = rup['metadata']['lat']
    evconf['evloc']['centroid_lon'] = rup['metadata']['lon']
    evconf['evloc']['hypo_depth'] = rup['metadata']['depth']
    ptlist = []
    allpts = len(rup['features'][0]['geometry']['coordinates'][0][0])
    for pt in rup['features'][0]['geometry']['coordinates'][0][0]:
        ptlist.append(Point(depth=pt[2], latitude=pt[1], longitude=pt[0]))
    topedge = ptlist[:allpts//2]
    bottomedge = ptlist[allpts//2:-1][::-1]
    flen = geodetic.distance(topedge[0].longitude, topedge[0].latitude, topedge[0].depth,
        topedge[-1].longitude, topedge[-1].latitude, topedge[-1].depth)
    fmesh = setFaultMeshSpacing(evconf, flen)
    faultplane = ComplexFaultSurface.from_fault_data(
            edges=[Line(topedge), Line(bottomedge)],
            mesh_spacing=fmesh)
    rctx = RuptureContext()
    if abs(evconf['evmech']['dip'] - 90.) < 0.01:
        rctx.strike = faultplane.get_strike()
        dx = topedge[-1].x - topedge[0].x
        dy = topedge[-1].y - topedge[0].y
        theta = degrees(atan(dx/dy)) # strike
        if topedge[0].y > topedge[-1].y:
            approx_strike = 180. + theta
        elif topedge[0].x > topedge[-1].x:
            approx_strike = 360. + theta
        else:
            approx_strike = theta
        if abs(rctx.strike - approx_strike) > 90.:
            if rctx.strike > 180.:
                rctx.strike -= 180.
            else:
                rctx.strike += 180.
    else:
        rctx.strike = faultplane.get_strike()
    evconf['evmech']['strike'] = rctx.strike
    rctx.rake = evconf['evmech']['rake']
    rctx.dip = evconf['evmech']['dip']
    rctx.mag = evconf['mag']
    rctx.hypo_depth = evconf['evloc']['hypo_depth']
    rctx.width = faultplane.get_width()
#    rctx.width = geodetic.distance(ptlist[0].longitude, ptlist[0].latitude, ptlist[0].depth,
#            ptlist[-2].longitude, ptlist[-2].latitude, ptlist[-2].depth)
    rctx.ztor = 0.1
    if False:
        import matplotlib.pyplot as plt
        plt.plot([p.longitude for p in ptlist], [p.latitude for p in ptlist])
        plt.scatter(faultplane.mesh.lons, faultplane.mesh.lats)
        plt.savefig(evconf['evmech']['geometry'].replace('.json', '.png'))
    return evconf, [rctx], [faultplane]

def createSubFaultRuptureContexts(evconf, calcconf):
    '''
    Create fault-specific ruptures for magnitudes in range
    Args:
    - evconf: event config
    - calcconf: calculation config
    Return:
    - lists, RuptureContexts and faultplanes
    '''
    if not os.path.isfile(evconf['evmech']['geometry']):
        logging.warning(f'Specified geometry file {evconf["evmech"]["geometry"]} is not found')
        return None, None

    import shapely as shp
    import shapely.ops as ops
    import pyproj
    from json import JSONDecoder

    # Set up the projections
    wgs84 = pyproj.Proj(init='epsg:4326')
    nz = pyproj.Proj(init=f'epsg:{calcconf["fault-specific"]["epsg"]}')
    project = pyproj.Transformer.from_proj(wgs84, nz)
    rev_project = pyproj.Transformer.from_proj(nz, wgs84)

    # Read in the fault geojson
    with open(evconf['evmech']['geometry'], 'r') as fin:
        infault = JSONDecoder().decode(fin.read())
    fault = shp.geometry.LineString([(p[0], p[1]) for p in infault['coordinates']])
    fault_cart = ops.transform(project.transform, fault)

    # Set parameters that won't change
    seismogenic_depth = evconf['seisstruc']['seismogenic_depth']
    scalrel = getScalingRelation(calcconf)
    flen = scalrel.get_median_length(evconf['mag'], evconf['evmech']['rake'])
    fwid = scalrel.get_median_width(evconf['mag'], evconf['evmech']['rake'])
    if flen > fault_cart.length / 1000.:
        logger.error(f'Fault is too small {fault_cart.length:.4f} for a M{evconf["mag"]:.1f} event {flen:.4f}')
        return None, None
    # Note that mag range extends width relation beyond validity, so fix assumes
    # len = wid when wid > len, i.e. aspect ratio 1.
    if fwid > flen: 
        fwid = flen
    farea = scalrel.get_median_area(evconf['mag'], evconf['evmech']['rake'])
    logger.info(f'Fault dimensions: {farea}, {flen}, {fwid}, {flen*fwid}, {flen/fwid}')
    xcorr = 0.
    if evconf['evmech']['dip'] != 90.:
        xcorr = cos(radians(evconf['evmech']['dip'])) * fwid
    if xcorr < 1e-3: # Ignore corrections smaller than 1m
        xcorr = 0.

    # Set the iteration for multiple overlapping fault patches
    # Overlap is 10% or 20 km
    dist_step = 0
    overlap = min([20.*1000., flen*1000.*0.1])
    n_subfaults = round(((fault_cart.length)-(flen*1000.))/overlap)
    if n_subfaults > 0:
        dist_step = ((fault_cart.length)-(flen*1000.)) / n_subfaults
    l_rctx = []
    l_faultplane = []
    for sind in range(n_subfaults + 1):
        # Create rupture context
        rctx = RuptureContext()
        rctx.rake = evconf['evmech']['rake']
        rctx.dip = evconf['evmech']['dip']
        rctx.mag = evconf['mag']
        rctx.hypo_depth = evconf['evloc']['hypo_depth']
        rctx.width = fwid
        centroid_depth = evconf['evloc']['hypo_depth']
        if centroid_depth is None:
            centroid_depth = getKaklamanosCentroidDepth(rctx)
            rctx.hypo_depth = centroid_depth
            evconf['evloc']['hypo_depth'] = centroid_depth
        rctx, maxz, centroid_depth = adjustRCTXparams(rctx, seismogenic_depth, centroid_depth)

        # Step through and create sub fault
        start_dist = sind * dist_step 
        end_dist = start_dist + (flen * 1000.)
        sbf = ops.substring(fault_cart, start_dist, end_dist)
        if rctx.dip == 90.:
            b_sbf = sbf
        else:
            dx = sbf.coords[-1][0] - sbf.coords[0][0]
            dy = sbf.coords[-1][1] - sbf.coords[0][1]
            theta = degrees(atan(dx/dy)) # strike
            if sbf.coords[0][1] > sbf.coords[-1][1]:
                approx_strike = 180. + theta
            elif sbf.coords[0][0] > sbf.coords[-1][0]:
                approx_strike = 360. + theta
            else:
                approx_strike = theta
            # Start each with positive
            xcorr = abs(xcorr)
            side = 'left'
            delta_strike = abs(approx_strike - evconf['evmech']['strike'])
            delta_strike = delta_strike if delta_strike < 180. else 360. - delta_strike 
            if delta_strike < 90. and xcorr > 0.:
                xcorr *= -1.
                side = 'right'
            if int(shp.__version__.split('.')[0]) >= 2:
                b_sbf = sbf.offset_curve(xcorr * 1000., join_style=2)
            else:
                b_sbf = sbf.parallel_offset(abs(xcorr * 1000), side, join_style=2)
        sb_geo = ops.transform(rev_project.transform, sbf)
        b_sb_geo = ops.transform(rev_project.transform, b_sbf)
        disttol = 1. # km
        topedge = [Point(depth=rctx.ztor, latitude=pt[1], longitude=pt[0]) for pt in sb_geo.coords]
        bottomedge = [Point(depth=maxz, latitude=pt[1], longitude=pt[0]) for pt in b_sb_geo.coords]
        if topedge[0].distance(topedge[-1]) < disttol:
            continue
        if bottomedge[0].distance(bottomedge[-1]) < disttol:
            continue
        flen_tmp = geodetic.distance(topedge[0].longitude, topedge[0].latitude, topedge[0].depth, 
            topedge[-1].longitude, topedge[-1].latitude, topedge[-1].depth)
        fmesh = setFaultMeshSpacing(evconf, flen_tmp)
        faultplane = ComplexFaultSurface.from_fault_data(
            edges=[Line(topedge), Line(bottomedge)],
            mesh_spacing=fmesh)
        l_faultplane.append(faultplane)
        l_rctx.append(rctx)
    return l_rctx, l_faultplane

def createRuptureContext(evconf, calcconf, flen = None):
    '''
    Creates RuptureContext based on configuration file input for a simple, single planar surface
    defined by centroid latitude and longitude, strike, dip and rake. Magnitude and scaling 
    relation (from configuration file) are used to determine fault length and width. A seismogenic
    depth (from configuration file) is used to limit width and can modify centroid depth for
    large faults. To compute rupture plane corners from centroid, openquake geodetic functions
    are used, but note that errors accumulate for large distances. 
    Args:
    - evconf: event configuration
    - calcconf: calculation configuration
    Return:
    - rctx: RuptureContext for rupture
    - faultplane: CurvedFaultSurface for rupture
    '''
    seismogenic_depth = evconf['seisstruc']['seismogenic_depth']
    scalrel = getScalingRelation(calcconf)
    rctx = RuptureContext()
    rctx.rake = evconf['evmech']['rake']
    rctx.dip = evconf['evmech']['dip']
    rctx.mag = evconf['mag']
    rctx.hypo_depth = evconf['evloc']['hypo_depth']
    centroid_depth = evconf['evloc']['hypo_depth']
    if centroid_depth is None:
        centroid_depth = getKaklamanosCentroidDepth(rctx)
        rctx.hypo_depth = centroid_depth
        evconf['evloc']['hypo_depth'] = centroid_depth
    if flen is None:
        flen = scalrel.get_median_length(rctx.mag, rctx.rake)
    fwid = scalrel.get_median_width(rctx.mag, rctx.rake)
    # Note that mag range extends width relation beyond validity, so fix assumes
    # len = wid when wid > len, i.e. aspect ratio 1.
    rctx.width = min(fwid, flen)   # aspect ratio at least 1, as before
    rctx, maxz, centroid_depth = adjustRCTXparams(rctx, seismogenic_depth, centroid_depth)
    rctx.strike = evconf['evmech']['strike']

    spacing = setFaultMeshSpacing(evconf, flen)
    faultplane = build_curved_surface(
        evconf['evloc']['centroid_lon'], evconf['evloc']['centroid_lat'],
        rctx.strike, rctx.dip, flen, rctx.width, rctx.ztor, maxz, spacing)
    logger.info(f'Curved rupture: L {flen:.3f} W {rctx.width:.3f} ztor {rctx.ztor:.2f} '
                f'maxz {maxz:.2f} mesh {faultplane.mesh.shape} spacing <= {spacing:.3f} km')

    return [rctx], [faultplane]

# --------------------------------------------------------------------------
# Distance Context
# --------------------------------------------------------------------------

def make_pga_lop(evconf, calcconf, rctx, faultplane, bPlots = False):
    '''
    Create Distance and Sites Contexts for a list of points
    Args:
    - evconf: event configuration
    - calcconf: calculation configuration
    - rctx: RuptureContext for fault
    - faultplane: OQ fault classes for fault
    - bPlots: boolean to control plot generation
    Return:
    - dctx: DistanceContext for the list of points
    '''
    if not os.path.isfile(calcconf['points']['points_file']):
        return None, None
    lats, lons, lvs30 = rdPoints(calcconf)
    mesh = Mesh(lons=np.asarray(lons), lats=np.asarray(lats), depths=np.zeros_like(np.asarray(lons)))
    dctx = DistancesContext()
    dctx.rjb = faultplane.get_joyner_boore_distance(mesh)
    if dctx.rjb.shape[0] != mesh.shape[0]:
        np.reshape(dctx.rjb, mesh.shape)
    ### JADEBUG 
#   # Noticed significant errors between computed rjb and distance between points for large fault
#   # sizes (several 100s km) and certain azimuths when siting in NZ. Not sure how general these error
#   # accumulations are, but avoiding these scenarios in testing for now!
#    tmp = zip(dctx.rjb, mesh.lons, mesh.lats)
#    for rjb,x,y in sorted(tmp):
#        print(x,y,rjb, geodetic.distance(x, y, 0., faultplane.top_right.longitude, 
#                faultplane.top_right.latitude, rctx.ztor))
    ### JADEBUG
    dctx.rjb_var = None
    dctx.rrup_var = None
    dctx.rvolc = np.zeros_like(dctx.rjb) # no correction for travel path in volcanic region
    rhyp = []
    for x, y in zip(lons, lats):
        rhyp.append(geodetic.distance(x, y, 0., evconf['evloc']['centroid_lon'], 
                evconf['evloc']['centroid_lat'], rctx.hypo_depth))
    dctx.rhypo = np.asarray(rhyp).reshape(len(lats))
    dctx.rx = faultplane.get_rx_distance(mesh)
    dctx.ry0 = faultplane.get_ry0_distance(mesh)
    dctx.rrup = faultplane.get_min_distance(mesh).reshape(mesh.shape)
    sctx = createSiteContext(dctx.rjb.shape, lvs30)

    if bPlots:
        import matplotlib.pyplot as plt
        flat = []
        flon = []
        if isinstance(faultplane, ComplexFaultSurface):
            top = faultplane.surface_nodes[0].nodes[0].nodes[0].nodes[0]
            bottom = faultplane.surface_nodes[0].nodes[-1].nodes[0].nodes[0]
            flon.extend([float(x) for x in top.to_str().split('[')[1].split(']')[0].split(',')[::3]])
            flat.extend([float(x) for x in top.to_str().split('[')[1].split(']')[0].split(',')[1::3]])
            flon.extend([float(x) for x in bottom.to_str().split('[')[1].split(']')[0].split(',')[::3]])
            flat.extend([float(x) for x in bottom.to_str().split('[')[1].split(']')[0].split(',')[1::3]])
        else:
            for x in [faultplane.top_left, faultplane.top_right, faultplane.bottom_right, faultplane.bottom_left, faultplane.top_left]:
                flat.append(x.latitude)
                flon.append(x.longitude)
        for v, lbl in zip([dctx.rrup, dctx.rjb, dctx.rx, dctx.ry0, dctx.rhypo], ['rrup', 'rjb', 'rx', 'ry0', 'rhypo']):
            cb = plt.scatter(lons, lats, c=[log10(x) if x>0 else 0 for x in v])
            plt.scatter(evconf['evloc']['centroid_lon'], evconf['evloc']['centroid_lat'], marker='*', s=80)
            plt.plot(flon, flat)
            plt.colorbar(cb)
            plt.savefig(f"{lbl}_M{evconf['mag']:.1f}_Azi{int(rctx.strike):d}.png")
            plt.close()
    return dctx, sctx

def make_pga_pt(evconf, calcconf, rctx, faultplane, bPlots = False):
    '''
    Create Distance and Sites Contexts for a point at fixed Rjb alongside fault and with
    fixed vs30. Other distance measures are computed.
    Args:
    - evconf: event configuration
    - calcconf: calculation configuration
    - rctx: RuptureContext for fault
    - faultplane: OQ fault classes for fault
    - bPlots: boolean to control plot generation
    Return:
    - dctx: DistanceContext for the list of points
    '''
    rjbmin = calcconf['pt']['rjblogmin']
    rjbmax = calcconf['pt']['rjblogmax']
    rjbnum = ((rjbmax - rjbmin)/calcconf['pt']['rjblogstep']) + 1
    rjb = np.logspace(0., 3.5, num=71)
    dctx = DistancesContext()
    dctx.rjb = np.insert(rjb, 0, 0.01)
    #dctx.rjb = np.full((1, 1), rjb)
    dctx.rjb_var = None
    dctx.rrup_var = None
    dctx.rvolc = np.zeros_like(dctx.rjb) # no correction for travel path in volcanic region
    dctx.rhypo = np.sqrt(pow(dctx.rjb, 2) + pow(rctx.hypo_depth, 2))
    dctx.rx = dctx.rjb
    dctx.ry0 = np.zeros_like(dctx.rjb)
    dctx.rrup = dctx.rjb
    return dctx

def mesh_from_bb(calcconf, minlat, maxlat, minlon, maxlon):
    '''
    Make a mesh for use as distance context based on extent
    Args:
    - calcconf
    - minlat: southern latitude
    - maxlat: northern latitude
    - minlon: western longitude
    - maxlon: eastern longitude
    Return:
    - mesh
    '''
    xlim = geodetic.distance(minlon, maxlat, 0., maxlon, maxlat, 0.)
    ylim = geodetic.distance(minlon, minlat, 0., minlon, maxlat, 0.)
    dkm = calcconf['grid']['griddkm']
    nx = ceil(xlim/dkm)
    xdist = nx*dkm
    inlons, lats, depths = geodetic.npoints_towards(minlon, maxlat, 0., 90., xdist, 0., nx+1)
    ny = ceil(ylim/dkm)
    ydist = ny*dkm
    lons, inlats, depths = geodetic.npoints_towards(minlon, minlat, 0., 0., ydist, 0., ny+1)
    lons, lats = np.meshgrid(inlons, inlats)
    mesh = Mesh(lons=lons.ravel(), lats=lats.ravel(), depths=None)
    return mesh

def make_mesh(evconf, calcconf, faultplane):
    '''
    Make a mesh for use as distance context
    Args:
    - evconf: event configuration
    - calcconf: calc configuration
    - faultplane: complex fault plane
    Return:
    - mesh
    '''
    # ----
    # Empirical estimate for maximum distance needed in template grid
    # ----
    maxdist = max([evconf['mag']*115. - 400., evconf['mag']*40 - 95])
    flen = faultplane.get_area()/faultplane.get_width()
    fwid = faultplane.get_width()
    bb = faultplane.get_bounding_box()
    clon = bb.west + ((bb.east - bb.west) / 2.)
    clat = bb.south + ((bb.north - bb.south) / 2.)
    xlim = geodetic.distance(clon, clat, 0., bb.east, clat, 0.) + maxdist
    ylim = geodetic.distance(clon, clat, 0., clon, bb.north, 0.) + maxdist
    logger.info(f"Mag {evconf['mag']:.1f}  Max dist {maxdist:.4f} Rup len {flen:.4f} Rup wid {fwid:.4f} "
                f"xlim {xlim:.4f} ylim {ylim:.4f} ztor {faultplane.get_top_edge_depth():.2f}")
    dkm = calcconf['grid']['griddkm']
    nx = ceil(xlim/dkm)
    xdist = nx*dkm
    lons, lats, depths = geodetic.npoints_towards(clon, clat, 0., 270., xdist, 0., nx+1)
    lonsr = np.flip(lons)
    lons, lats, depths = geodetic.npoints_towards(clon, clat, 0., 90., xdist, 0., nx+1)
    inlons = np.concatenate([lonsr[:-1], lons])
    ny = ceil(ylim/dkm)
    ydist = ny*dkm
    lons, lats, depths = geodetic.npoints_towards(clon, clat, 0., 180., ydist, 0., ny+1)
    latsr = np.flip(lats)
    lons, lats, depths = geodetic.npoints_towards(clon, clat, 0., 0., ydist, 0., ny+1)
    inlats = np.concatenate([latsr[:-1], lats])
    lons, lats = np.meshgrid(inlons, inlats)
    mesh = Mesh(lons=lons.ravel(), lats=lats.ravel(), depths=None)
    return mesh

def make_pga_grid(evconf, calcconf, rctx, faultplane, bPlots = False):
    '''
    Create Distance and Sites Contexts for a grid of points, fixed vs30
    Args:
    - evconf: event configuration
    - calcconf: calculation configuration
    - rctx: RuptureContext for fault
    - faultplane: OQ fault classes for fault
    - bPlots: boolean to control plot generation
    Return:
    - dctx: DistanceContext for the list of points
    '''
    if 'mesh' not in calcconf:
        mesh = make_mesh(evconf, calcconf, faultplane)
    else:
        mesh = calcconf['mesh']
    dctx = DistancesContext()
    dctx.rjb = faultplane.get_joyner_boore_distance(mesh)
    dctx.rjb_var = None
    dctx.rrup_var = None
    dctx.rvolc = np.zeros_like(dctx.rjb) # no correction for travel path in volcanic region
    rhyp = []
    bb = faultplane.get_bounding_box()
    clon = bb.west + ((bb.east - bb.west) / 2.)
    clat = bb.south + ((bb.north - bb.south) / 2.)
    for y, x in zip(mesh.lats, mesh.lons):
        rhyp.append(geodetic.distance(x, y, 0., clon, clat, rctx.hypo_depth))
    dctx.rhypo = np.asarray(rhyp)
    dctx.rx = faultplane.get_rx_distance(mesh)
    dctx.ry0 = faultplane.get_ry0_distance(mesh)
    dctx.rrup = faultplane.get_min_distance(mesh)
    nr = len(set(mesh.lats))
    nc = len(set(mesh.lons))

    if bPlots:
        rjb = np.reshape(dctx.rjb, (nr, nc))
        rvolc = np.reshape(dctx.rvolc, (nr, nc))
        rhypo = np.reshape(dctx.rhypo, (nr, nc))
        rx = np.reshape(dctx.rx, (nr, nc))
        ry0 = np.reshape(dctx.ry0, (nr, nc))
        rrup = np.reshape(dctx.rrup, (nr, nc))
        import matplotlib.pyplot as plt
        for v, lbl in zip([rrup, rjb, rx, ry0, rhypo], ['rrup', 'rjb', 'rx', 'ry0', 'rhypo']):
            cb = plt.imshow(v, origin='lower')
            plt.colorbar(cb)
            plt.savefig(f"{lbl}_M{evconf['mag']:.1f}.png")
            plt.close()
    return dctx, nr, nc

# --------------------------------------------------------------------------
# Compute Ground Motion
# --------------------------------------------------------------------------

def ln2log(inx):
    '''
    Convert PGV in ln(m/s) to log10(m/s)
    Args:
    - Numpy array of PGV values in ln(m/s)
    Return:
    - Numpy array of PGV values in log10(m/s)
    '''
    return np.log10(np.exp(inx))

def lng2cm(inx):
    '''
    Convert PGA in ln(g) to log10(cm/s/s)
    Args:
    - Numpy array of PGA values in ln(g)
    Return:
    - Numpy array of PGA values in log10(cm/s/s)
    '''
    inx = np.log10(np.exp(inx)) + log10(980.665)
    return inx

def computeGM(gmpeconf, evconf, calcconf):
    '''
    Compute ground motion using openquake functionality. Use configuration files to define
    the fault plane and earthquake parameters, points at which to calculate ground motion,
    GMPEs and calculation settings. Ground motion computed is PGA in log10(cm/s/s) for
    greater of two horizontals.
    Args:
    - gmpeconf: GMPE configuration
    - evconf: event configuration
    - calcconf: calculation configuration
    Return:
    - gm: dictionary with magnitude as key and values: median PGA in log10(cm/s/s), 
    - faultplane: OQ fault classes for fault
    '''
    rups = createRuptures(evconf, calcconf)
    template_sets = None
    stn_mesh = None
    if 'gmtype' in calcconf:
        if calcconf['gmtype'].lower() == 'pga':
            IMT = imt.PGA()
        elif calcconf['gmtype'].lower() == 'pgv':
            IMT = imt.PGV()
        else:
            logger.warning(f'ground motion type {calcconf["gmtype"]} not supported')
            return None, None, None
    else:
        logger.warning('defaulting ground motion type to PGA')
        IMT = imt.PGA()

    if 'fault-specific' in calcconf:
        template_sets = createTemplateSets([(m, clat, clon) for m in rups for (clat, clon) in rups[m]], calcconf)
        if 'points' in calcconf and 'stnmaskdist' in calcconf['points'] and calcconf['points']['stnmaskdist'] > 0.:
            lats, lons, lvs30 = rdPoints(calcconf)
            if lats is not None:
                stn_mesh = Mesh(lons=np.asarray(lons), lats=np.asarray(lats), depths=np.zeros_like(np.asarray(lons)))
        if 'grid' in calcconf and calcconf['grid']['compute']:
            for i in sorted(template_sets):
                l_mesh_lats = []
                l_mesh_lons = []
                for mag in sorted(template_sets[i]):
                    for [clat, clon] in template_sets[i][mag]:
                        evconf['mag'] = mag
                        bb = make_mesh(evconf, calcconf, rups[mag][(clat, clon)][1]).get_convex_hull().get_bbox()
                        l_mesh_lats.append(bb[1])
                        l_mesh_lats.append(bb[3])
                        l_mesh_lons.append(bb[0])
                        l_mesh_lons.append(bb[2])
                bb = utils.get_spherical_bounding_box(l_mesh_lons, l_mesh_lats)
                template_sets[i]['mesh'] = mesh_from_bb(calcconf, bb.south, bb.north, bb.west, bb.east)
                if stn_mesh is not None:
                    dists = stn_mesh.get_min_distance(template_sets[i]['mesh'])
                    template_sets[i]['mask'] = [0 if d > calcconf['points']['stnmaskdist'] else 1 for d in dists];

    # --------------------------------------------------------------------------
    # Get multigmpe from config
    # --------------------------------------------------------------------------
    mgmpe = MultiGMPE.__from_config__(gmpeconf)
    gm = {}
    for mag in sorted(rups):
        for centroid_lat, centroid_lon in sorted(rups[mag]): 
            evconf['mag'] = mag
            rctx, faultplane = rups[mag][(centroid_lat, centroid_lon)]
            # --------------------------------------------------------------------------
            # Distance and Source contexts
            # --------------------------------------------------------------------------
            if 'grid' in calcconf and calcconf['grid']['compute']:
                if template_sets is not None:
                    for i in template_sets:
                        if mag in template_sets[i] and [centroid_lat, centroid_lon] in template_sets[i][mag]:
                            calcconf['mesh'] = template_sets[i]['mesh']
                            if stn_mesh is not None:
                                calcconf['mask'] = template_sets[i]['mask']
                dctx, nr, nc = make_pga_grid(evconf, calcconf, rctx, faultplane, bPlots = calcconf['plots'])
                sctx = createSiteContext(dctx.rjb.shape, calcconf['grid']['vs30'])
            if 'points' in calcconf and calcconf['points']['compute']:
                dctx, sctx = make_pga_lop(evconf, calcconf, rctx, faultplane, bPlots = calcconf['plots'])
            if 'pt' in calcconf and calcconf['pt']['compute']:
                dctx = make_pga_pt(evconf, calcconf, rctx, faultplane, bPlots = calcconf['plots'])
                sctx = createSiteContext(dctx.rjb.shape, calcconf['pt']['vs30'])
            # --------------------------------------------------------------------------
            # Compute ground motion
            # --------------------------------------------------------------------------
            lmean_mgmpe, lmean_sd = mgmpe.get_mean_and_stddevs(sctx, rctx, dctx, IMT, [const.StdDev.TOTAL])
            if 'grid' in calcconf and calcconf['grid']['compute']:
                lmean_mgmpe = np.reshape(lmean_mgmpe, (nr, nc))
                lmean_sd = np.reshape(lmean_sd, (nr, nc))
            # US ShakeAlert measures largest of two horizontals (FFD2)
            # Seiscomp measures peak of real-time root or sum or squares of two horizontals
            # Most GMPEs use geometric mean measures (GM, GMRotD50 etc.) which are smaller
            # than either of the two above measures. Note that no conversion to the latter 
            # exists, but to the former is available with either class (Beyer & Bommer or
            # Boore & Kishida). Since the former is smaller than the latter, converting to
            # the former gets us closer...
            if mgmpe.DEFINED_FOR_INTENSITY_MEASURE_COMPONENT != const.IMC.GREATER_OF_TWO_HORIZONTAL:
                logger.info('Converting component')
                bk17 = BooreKishida2017(
                    mgmpe.DEFINED_FOR_INTENSITY_MEASURE_COMPONENT, const.IMC.GREATER_OF_TWO_HORIZONTAL
                )
                lmean_mgmpe = bk17.convertAmpsOnce(IMT, lmean_mgmpe, dctx.rrup, rctx.mag)
            # Method get_mean_and_stddevs() of actual GMPE implementations is supposed to return the 
            # mean value as a natural logarithm of intensity.
            if mag not in gm:
                gm[mag] = {}
            if IMT == imt.PGA():
                ogrid = lng2cm(lmean_mgmpe)
                ogrid_psd = lng2cm(lmean_mgmpe + lmean_sd)
                ogrid_msd = lng2cm(lmean_mgmpe - lmean_sd)
            else:
                ogrid = ln2log(lmean_mgmpe)
                ogrid_psd = ln2log(lmean_mgmpe + lmean_sd)
                ogrid_msd = ln2log(lmean_mgmpe - lmean_sd)
            if stn_mesh is not None:
                ogrid = apply_mask(ogrid, calcconf, -4.)
                ogrid_psd = apply_mask(ogrid_psd, calcconf, -4.)
                ogrid_msd = apply_mask(ogrid_msd, calcconf, -4.)
            gm[mag][(centroid_lat, centroid_lon)] = [ogrid, faultplane, dctx.rjb, ogrid_psd, ogrid_msd]
    return gm, evconf, template_sets

# --------------------------------------------------------------------------
# FinDer Configuration Files
# --------------------------------------------------------------------------

def apply_mask(ingrid, calcconf, maskedval):
    '''
    Multiply an ingrid by a mask grid
    Args:
    - ingrid: input grid, likely template
    - calcconf: calculation configuration
    - maskedval: set all masked area to this value
    '''
    mask = np.reshape(calcconf['mask'], (len(set(calcconf['mesh'].lats)), len(set(calcconf['mesh'].lons))))
    ogrid = ingrid * mask
    ogrid[ogrid == 0] = maskedval
    return ogrid

def createTemplateSets(data, calcconf):
    '''
    Split a set of magnitudes and centroid locations in sets based on the allowable number using both
    max and min per magnitude
    Args:
    - data: list of [mag, centroid_lat, centroid_lat]
    - calcconf: configuration 
    Return:
    - 
    '''
    from math import ceil
    maxperset = calcconf['fault-specific']['maxperset']
    minperset = calcconf['fault-specific']['minperset']
    # Convert input list into dictionary with key as magnitude and centroid as value
    templates = {}
    for d in data:
        if d[0] not in templates:
            templates[d[0]] = [[float(d[1]), float(d[2])]]
        else:
            templates[d[0]].append([float(d[1]), float(d[2])])
    n_tot_sets = 0
    while len([t for m in templates for t in templates[m] if len(t) < 3]) > 0:
        logger.info(f'Templates without a set: {len([t for m in templates for t in templates[m] if len(t) < 3])}')
        # Minimum magnitude for this set
        minmag = None
        for mag in templates:
            t = [t for t in templates[mag] if len(t) == 2]
            if len(t) > 0:
                minmag = mag
                break
        if minmag is None:
            return templates, 0
        # Determine the number of minimum magnitude templates for each set
        sets = []
        ntot = len(templates[minmag])
        nsets = round(ntot/maxperset)
        if nsets == 0:
            nsets = 1
        basen = ntot//nsets
        left = ntot%basen
        extras = ceil((left)/nsets)
        logger.info(f'For minmag: {minmag}, # templates: {ntot}, # sets: {nsets}, min # in set {basen}, remainder: {left}, extras per set: {extras}')
        # Determine the start/stop indices for each set for the minimum magnitude templates
        rsum = 0
        for i in range(nsets):
            rsum += basen
            if left > 0:
                rsum += extras
                left -= extras
            sets.append(rsum)
        logger.info(f'Minmag template end indices {sets}')
        # Add templates from minimum magnitude
        setbb = []
        start = 0
        for i, end in enumerate(sets):
            tset = templates[minmag][start:end]
            for t in tset:
                t.append(i+n_tot_sets)
            sclat = tset[0][0]
            eclat = tset[-1][0]
            sclon = tset[0][1]
            eclon = tset[-1][1]
            setbb.append([sclat, eclat, sclon, eclon])
            start = end
        # Add templates from minimum magnitude
        maxmag = None
        tol = 0.01
        for i, bb in enumerate(setbb):
            if i == 0: 
                slat = bb[0]
                slon = bb[2]
            else:
                slat = (setbb[i-1][1] + bb[0])/2
                slon = (setbb[i-1][3] + bb[2])/2
            if i == len(setbb)-1:
                elat = bb[1]
                elon = bb[3]
            else:
                elat = (setbb[i+1][0] + bb[1])/2
                elon = (setbb[i+1][2] + bb[3])/2
            minclat = min([slat, elat]) - tol
            maxclat = max([slat, elat]) + tol
            minclon = min([slon, elon]) - tol
            maxclon = max([slon, elon]) + tol
            for mag in [m for m in templates if m > minmag]:
                if maxmag is not None and mag >= maxmag:
                    break
                # get all templates for this mag with centroids in min/max range
                n_tset = [t for t in templates[mag] if \
                        t[0] >= minclat and t[0] <= maxclat and \
                        t[1] >= minclon and t[1] <= maxclon]
                if maxmag is None and len(templates[mag]) > minperset and len(n_tset) < minperset:
                    logger.info(f'Set maxmag: {mag}')
                    maxmag = mag
                    break
                for t in n_tset:
                    t.append(i+n_tot_sets)
        n_tot_sets += len(sets)
    template_sets = {}
    for i in range(n_tot_sets):
        template_sets[i] = {}
        for mag in templates:
            templs = [t[0:2] for t in templates[mag] if t[-1] == i]
            if len(templs) == 0:
                continue
            template_sets[i][mag] = templs
    return template_sets

def createCentroidPolygon(calcconf, centroids):
    '''
    Create a polygon around an input set of centroids
    Args:
    - calcconf: calculation configuration
    - centroids: list of [lon, lat] points
    Return:
    -  polygon
    '''
    if len(centroids) < 2:
        # This should be a circle if 1 point
        return None
    if 'centroid_polygon_dist' not in calcconf['fault-specific']:
        return None

    import shapely as shp
    import shapely.ops as ops
    import pyproj
    # Set up the projections
    wgs84 = pyproj.Proj(init='epsg:4326')
    nz = pyproj.Proj(init=f'epsg:{calcconf["fault-specific"]["epsg"]}')
    project = pyproj.Transformer.from_proj(wgs84, nz)
    rev_project = pyproj.Transformer.from_proj(nz, wgs84)
    # Create line and buffer
    line = shp.geometry.LineString(centroids)
    line_cart = ops.transform(project.transform, line)
    xcorr = calcconf['fault-specific']['centroid_polygon_dist']
    poly_cart = line_cart.buffer(xcorr * 1000, cap_style=1)
    poly = ops.transform(rev_project.transform, poly_cart)
    npoly = poly.simplify(0.01, preserve_topology=False)
    return npoly


