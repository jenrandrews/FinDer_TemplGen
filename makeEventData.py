#!/usr/bin/env python

import os
import sys
import time
import argparse
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
matplotlib.use('Agg')
from math import log10, cos, radians


import wrapOQ as woq
from openquake.hazardlib.geo.surface import ComplexFaultSurface

def plot_template(arr, fname):
    plt.imshow(arr, origin='lower')
    plt.colorbar()
    plt.savefig(fname)
    plt.close()
    return

if __name__ == "__main__":
    import logging.config
    from DEFLOG import DEFLOG
    DEFLOG['handlers']['fileHandler']['filename'] = f'makeEventData_{time.strftime("%y%m%dT%H%M%S", time.gmtime(time.time()))}.log'
    logging.config.dictConfig(DEFLOG)

    # --------------------------------------------------------------------------
    # Minimal config dictionary
    # --------------------------------------------------------------------------
    parser = argparse.ArgumentParser(description='Make FinDer templates using ShakeMap/openquake')
    parser.add_argument('--gmpe', '-g', action='store', required=True, 
        dest='gmpeconf', help='GMPE configuration file')
    parser.add_argument('--event', '-e', action='store', required=True, 
        dest='evconf', help='Event configuration file')
    parser.add_argument('--calc', '-c', action='store', required=True, 
        dest='calcconf', help='Calculation configuration file')
    args = parser.parse_args()

    gmpeconf = woq.rdConfig(args.gmpeconf)
    evconf = woq.rdConfig(args.evconf)
    calcconf = woq.rdConfig(args.calcconf)

    if 'gmtype' in calcconf:
        if calcconf['gmtype'] in ['PGA', 'PGV']:
            imtstr = calcconf['gmtype'].upper()
        else:
            logging.critical(f'ground motion type {calcconf["gmtype"]} not supported')
            exit(1)
    else:
        logging.warning('defaulting ground motion type to PGA')
        imtstr = 'PGA'

    rdir = evconf['evmech']['geometry']
    if os.path.isdir(rdir):
        rlist = [os.path.join(rdir, r) for r in sorted(os.listdir(rdir))]
    elif os.path.isfile(rdir):
        rlist = [rdir]
    else:
        logging.error(f'Rupture geometry {rdir} is incorrectly specified')
        exit()

    if 'grid' in calcconf and calcconf['grid']['compute']:
        if 'rupinfo' in calcconf and calcconf['rupinfo']:
            fout = open('rupinfo.tbl', 'w')
            fout.write(f"Depth: {evconf['evloc']['hypo_depth']:.1f} Dip: {evconf['evmech']['dip']:.1f}\n")
            fout2 = open('template_info.txt', 'w')

    for f in sorted(rlist):
        if f.find('.json') == -1:
            continue
        evconf['evmech']['geometry'] = f
        rdir = os.sep.join(f.split(os.sep)[:-1])
        fname = f.split(os.sep)[-1]
        nind = fname.replace('rupture_','').replace('.json','')
        gm, evconf, _ = woq.computeGM(gmpeconf, evconf, calcconf)
        if gm is None:
            logging.critical('computeGM failed')
            exit()
        for mag in gm:
            for (centroid_lat, centroid_lon) in gm[mag]:
                lmean_mgmpe, faultplane, rjb, _, _ = gm[mag][(centroid_lat, centroid_lon)]
        maxpga = np.amax(lmean_mgmpe)
        logging.info(f'Max PGA: {maxpga:.4f}')
        if maxpga < log10(2.):
            logging.info('All PGA below 2 cm/s/s threshold, no output files written')
            exit()

        # --------------------------------------------------------------------------
        # Write out data
        # --------------------------------------------------------------------------
        if 'points' in calcconf and calcconf['points']['compute']:
            fin = open(calcconf['points']['points_file'], 'r')
            lats = []
            lons = []
            stnnames = []
            for l in fin:
                fs = l.split()
                lons.append(float(fs[1]))
                lats.append(float(fs[0]))
                stnnames.append(fs[-1])
            fin.close() 
        
            clat = evconf['evloc']['centroid_lat']
            clon = evconf['evloc']['centroid_lon']
            strike = round(evconf['evmech']['strike'])
            oname = f'data_0_{nind}_{imtstr}_{clat:.4f}_{clon:.4f}_{mag:.2f}_{strike:03d}'
            fout3 = open(os.path.join(rdir, oname), 'w')
            fout3.write(f'#  {clat:.4f}  {clon:.4f}  {mag:.2f}  {strike:03d}\n')
            for pga, lat, lon, stnn, dist in zip(lmean_mgmpe.tolist()[0], lats, lons, stnnames, rjb):
                #fout.write(f'{lat:.5f} {lon:.5f} {pga:.5f}\n')
                fout3.write(f'{lat:.5f} {lon:.5f} {pga:.5f} {dist:.2f}\n')
            fout3.close()
            if calcconf['plots']:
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
                plt.scatter(lons, lats, c=lmean_mgmpe)
                plt.plot(flon, flat)
                plt.scatter(evconf['evloc']['centroid_lon'], evconf['evloc']['centroid_lat'], marker='*', s=80)
                plt.colorbar()
                plt.savefig(f'{oname}.png')
                plt.close()

        if 'grid' in calcconf and calcconf['grid']['compute']:
            dkm = calcconf['grid']['griddkm']
            flen = faultplane.get_area()/faultplane.get_width()
            oname = os.path.join(rdir, f'template_{imtstr}_L{flen:.6f}_Azi0.txt')
            if 'rupinfo' in calcconf and calcconf['rupinfo']:
                if isinstance(faultplane, ComplexFaultSurface):
                    top = faultplane.get_top_edge_depth()
                    bottom = float(faultplane.surface_nodes[0].nodes[-1].nodes[0].nodes[0].to_str().split('[')[1].split(']')[0].split(',')[-1])
                else:
                    top = min(faultplane.top_left.depth, faultplane.top_right.depth)
                    bottom = max(faultplane.bottom_left.depth, faultplane.bottom_right.depth)
                fout.write(f'{mag:.1f} {flen:.4f} {faultplane.get_width():.4f} {top:.2f} {bottom:.2f}\n')
                fout2.write(f'{flen:.6f} {oname} {mag:.1f}\n')
            hstr = f'{lmean_mgmpe.shape[1]:d} {lmean_mgmpe.shape[0]:d}\n{flen:f} 0 {dkm:.1f}'
            np.savetxt(oname, lmean_mgmpe, fmt='%.6e', header=hstr, comments='')

            if calcconf['plots']:
                plot_template(lmean_mgmpe, f'templ_{imtstr}_M{mag:.1f}.png')

            if calcconf['grid']['asym']:
                oname = os.path.join(rdir, f'template_{imtstr}_L{flen:.6f}_Azi0_asym.txt')
                xcorr = 0.
                if evconf['evmech']['dip'] != 90.:
                    xcorr = cos(radians(evconf['evmech']['dip'])) * faultplane.get_width()
                xcorr = abs(xcorr)
                if xcorr < 1e-3: # Ignore corrections smaller than 1m
                    xcorr = 0.
                masklonind = np.floor(lmean_mgmpe.shape[1]/2).astype(int) - round(xcorr/dkm)
                lmean_mgmpe[:,:masklonind] = -2.0
                np.savetxt(oname, lmean_mgmpe, fmt='%.6e', header=hstr, comments='')

                if calcconf['plots']:
                    plot_template(lmean_mgmpe, f'templ_{imtstr}_M{mag:.1f}_asym.png')

    if 'grid' in calcconf and calcconf['grid']['compute']:
        if 'rupinfo' in calcconf and calcconf['rupinfo']:
            fout.close()
            fout2.close()
