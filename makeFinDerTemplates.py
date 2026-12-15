#!/usr/bin/env python

import time
import argparse
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
matplotlib.use('Agg')
from math import cos, radians

import wrapOQ as woq

def plot_template(arr, fname):
    plt.imshow(arr, origin='lower')
    plt.colorbar()
    plt.savefig(fname)
    plt.close()
    return

if __name__ == "__main__":
    import logging.config
    from DEFLOG import DEFLOG
    DEFLOG['handlers']['fileHandler']['filename'] = f'makeFinDerTemplates_{time.strftime("%y%m%dT%H%M%S", time.gmtime(time.time()))}.log'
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

    gm, _, _ = woq.computeGM(gmpeconf, evconf, calcconf)
    if gm is None:
        logging.critical('computeGM failed')
        exit(1)

    dkm = calcconf['grid']['griddkm']
    bRupinfo = bool(calcconf.get('rupinfo'))

    if bRupinfo:
        fout = open('rupinfo.tbl', 'w')
        fout.write(f"Depth: {evconf['evloc']['hypo_depth']:.1f} Dip: {evconf['evmech']['dip']:.1f}\n")
        fout2 = open('template_info.txt', 'w')
    for mag in gm:
        for (centroid_lat, centroid_lon) in gm[mag]:
            lmean_mgmpe, faultplane, rjb, _, _ = gm[mag][(centroid_lat, centroid_lon)]
            flen = faultplane.get_area()/faultplane.get_width()
            oname = f'template_{imtstr}_L{flen:.6f}_Azi0.txt'
            if bRupinfo:
                ztop = min(faultplane.top_left.depth, faultplane.top_right.depth)
                zbot = max(faultplane.bottom_left.depth, faultplane.bottom_right.depth)
                fout.write(f'{mag:.1f} {flen:.4f} {faultplane.get_width():.4f} {ztop:.2f} {zbot:.2f}\n')
                fout2.write(f'{flen:.6f} {oname} {mag:.1f}\n')
            hstr = f'{lmean_mgmpe.shape[1]:d} {lmean_mgmpe.shape[0]:d}\n{flen:f} 0 {dkm:.1f}'
            np.savetxt(oname, lmean_mgmpe, fmt='%.6e', header=hstr, comments='')

            if calcconf['plots']:
                plot_template(lmean_mgmpe, f'templ_{imtstr}_M{mag:.1f}.png')

            if calcconf['grid']['asym']:
                oname = f'template_{imtstr}_L{flen:.6f}_Azi0_asym.txt'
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

    if bRupinfo:
        fout.close()
        fout2.close()

