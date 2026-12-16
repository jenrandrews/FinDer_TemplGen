#!/usr/bin/env python

import time
import argparse
import matplotlib
import matplotlib.pyplot as plt
matplotlib.use('Agg')

import wrapOQ as woq

def plot_template(arr, fname):
    plt.imshow(arr, origin='lower')
    plt.colorbar()
    plt.savefig(fname)
    plt.close()
    return

def writeSetFile(calcconf, name, minflen, maxflen, minmag, maxmag, coords):
    if 'gmtype' in calcconf:
        if calcconf['gmtype'] in ['PGA', 'PGV']:
            imtstr = calcconf['gmtype'].upper()
        else:
            logging.critical(f'ground motion type {calcconf["gmtype"]} not supported')
            exit(1)
    else:
        logging.warning('defaulting ground motion type to PGA')
        imtstr = 'PGA'
    poly = woq.createCentroidPolygon(calcconf, coords)
    npstr = len(poly.exterior.coords)
    pstr = ' '.join([f'{p[1]:.6f},{p[0]:.6f}' for p in poly.exterior.coords])
    if False:
        plt.figure()
        plt.scatter([p[0] for p in coords], [p[1] for p in coords], marker='x', c='r')
        plt.plot([p[0] for p in poly.exterior.coords], [p[1] for p in poly.exterior.coords], c='b')
        plt.savefig('buffer.png')
    fout = open(f"{name}.txt", 'w')
    fout.write(f"TEMPLATE_SET_NAME   {name}\n")
    fout.write("TEMPLATE_TYPE       SPECIFIC\n")
    fout.write(f"TEMPLATE_DIRECTORY  conf/Templates_{imtstr}_{name}\n")
    fout.write(f"D_KM                {calcconf['grid']['griddkm']:.1f}\n")
    fout.write("LATITUDE_FILE       latitude.dat\n")
    fout.write("LONGITUDE_FILE      longitude.dat\n")
    fout.write(f"MIN_LENGTH          {minflen-1:.0f}\n")
    fout.write(f"MAX_LENGTH          {maxflen+1:.0f}\n")
    fout.write(f"MIN_MAG             {minmag-0.5:.3f}\n")
    fout.write(f"MAX_MAG             {maxmag:.3f}\n")
    fout.write("FAST_MAG_RANGE      1.0\n")
    fout.write("FAST_LATLON_RANGE   1.0\n")
    fout.write("TEMPLATE_INFO_FILE  template_info.txt\n")
    fout.write(f"CENTROID_POLYGON    {npstr} {pstr}\n")
    fout.close()
    return


if __name__ == "__main__":
    import os
    import logging.config
    from DEFLOG import DEFLOG
    DEFLOG['handlers']['fileHandler']['filename'] = f'make2DFaultSpecificFinDerTemplates_{time.strftime("%y%m%dT%H%M%S", time.gmtime(time.time()))}.log'
    logging.config.dictConfig(DEFLOG)
    logger = logging.getLogger(__name__)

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
            logger.critical(f'ground motion type {calcconf["gmtype"]} not supported')
            exit(1)
    else:
        logger.warning('defaulting ground motion type to PGA')
        imtstr = 'PGA'

    if not os.path.isfile(evconf['evmech']['geometry']):
        logging.critical(f'Specified geometry file {evconf["evmech"]["geometry"]} is not found')
        exit()

    gm, _, templ_sets = woq.computeGM(gmpeconf, evconf, calcconf)
    if gm is None:
        logging.critical('computeGM failed')
        exit()
    for tset in sorted(templ_sets):
        odir = '_'.join(['Templates', imtstr, calcconf['fault-specific']['name'], str(tset)])
        if not os.path.isdir(odir):
            os.mkdir(odir)

        dkm = calcconf['grid']['griddkm']
        if 'rupinfo' in calcconf and calcconf['rupinfo']:
            fout = open(os.path.join(odir, 'rupinfo.tbl'), 'w')
            fout.write(f"Depth: {evconf['evloc']['hypo_depth']:.1f} Dip: {evconf['evmech']['dip']:.1f}\n")
            fout2 = open(os.path.join(odir, 'template_info.txt'), 'w')
            with open(os.path.join(odir, 'latitude.dat'), 'w') as fout3:
                for lat in sorted(set(templ_sets[tset]['mesh'].lats)):
                    fout3.write(f'{lat:.6f}\n')
            with open(os.path.join(odir, 'longitude.dat'), 'w') as fout4:
                for lon in sorted(set(templ_sets[tset]['mesh'].lons)):
                    fout4.write(f'{lon:.6f}\n')
        minflen = maxflen = None
        for mag in sorted([m for m in templ_sets[tset] if m not in ['mesh', 'mask']]):
            for (centroid_lat, centroid_lon) in sorted(templ_sets[tset][mag]):
                lmean_mgmpe, faultplane, rjb, _, _ = gm[mag][(centroid_lat, centroid_lon)]
                fwid = faultplane.get_width()
                flen = faultplane.get_area()/fwid
                if minflen is None or flen < minflen:
                    minflen = flen
                if maxflen is None or flen > maxflen:
                    maxflen = flen
                oname = f'template_{imtstr}_L{flen:.6f}_W{fwid:.4f}_{centroid_lat:.4f}_{centroid_lon:.4f}.txt'
                hstr = f'{lmean_mgmpe.shape[1]:d} {lmean_mgmpe.shape[0]:d}\n{flen:f} 0 {dkm:.1f}'
                woq.np.savetxt(os.path.join(odir, oname), lmean_mgmpe, fmt='%.6e', header=hstr, comments='')

                if calcconf['plots']:
                    plot_template(lmean_mgmpe, f'templ_{imtstr}_M{mag:.3f}_{centroid_lat:.4f}_{centroid_lon:.4f}.png')

                ## Write out rupture_* files
                onamer = f'rupture_L{flen:.6f}_W{fwid:.4f}_{centroid_lat:.4f}_{centroid_lon:.4f}.txt'
                top = faultplane.surface_nodes[0].nodes[0].nodes[0].nodes[0]
                bottom = faultplane.surface_nodes[0].nodes[-1].nodes[0].nodes[0]
                with open(os.path.join(odir, onamer), 'w') as foutr:
                    for i in range(len(top.text)//3):
                        foutr.write(f'{top.text[i*3+1]} {top.text[i*3]} {top.text[i*3+2]}\n')
                    for i in range(len(bottom.text)//3-1, -1, -1):
                        foutr.write(f'{bottom.text[i*3+1]} {bottom.text[i*3]} {bottom.text[i*3+2]}\n')
                    foutr.write(f'{top.text[1]} {top.text[0]} {top.text[2]}\n')

                if 'rupinfo' in calcconf and calcconf['rupinfo']:
                    ztop = min([top.text[i*3+2] for i in range(len(top.text)//3)])
                    zbot = min([bottom.text[i*3+2] for i in range(len(bottom.text)//3)])
                    fout.write(f'{mag:.3f} {flen:.4f} {faultplane.get_width():.4f} {ztop:.2f} {zbot:.2f}\n')
                    fout2.write(f'{flen:.6f} {fwid:.6f} {centroid_lat:.6f} {centroid_lon:.6f} {mag:.3f} {oname} {onamer}\n')
        if 'rupinfo' in calcconf and calcconf['rupinfo']:
            fout.close()
            fout2.close()
            coords = [c for m in templ_sets[tset] for c in templ_sets[tset][m] if m not in ['mesh', 'mask']]
            mags = [m for m in templ_sets[tset] if m not in ['mesh', 'mask']]
            name = f'{calcconf["fault-specific"]["name"]}_{tset:d}'
            writeSetFile(calcconf, name, minflen, maxflen, min(mags), max(mags), [(c[1], c[0]) for c in coords])

