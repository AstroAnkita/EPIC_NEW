#!/usr/bin/env python3

# My modules
from readEW import readEW
from printline import printline

# Python modules
import sys
import numpy as np
from astropy.io import fits

# Help Message
PROGNAME = sys.argv[0].split('/')[-1]


def dTemp(data, a1, a2, b, c, d):
    T, logg, M = data[0], data[1], data[2]
    return a1*T + a2 + b*logg + c*M + d


def dlogg(data, a, b, c, d):
    T, logg, M = data[0], data[1], data[2]
    return a*T + b*logg + c*M + d


def dMetal(data, a, b, c1, c2, d):
    T, logg, M = data[0], data[1], data[2]
    return a*T + b*logg + c1*M + c2*M*M + d


def dTemp_lin(data, a1, b, c, d):
    T, logg, M = data[0], data[1], data[2]
    return a1*T + b*logg + c*M + d


def dlogg_lin(data, a, b1, c, d):
    T, logg, M = data[0], data[1], data[2]
    return a*T + b1*logg + c*M + d


def dMetal_lin(data, a, b, c1, d):
    T, logg, M = data[0], data[1], data[2]
    return a*T + b*logg + c1*M + d


def helpmessage():
    print('')
    print('Sort the EW files by lines')
    print('')
    print('Usage: ', PROGNAME, '(Options) [EW.dat]')
    print('')
    print('Options:  -help              Print this message.')
    print('')
    sys.exit(3)


if __name__ == '__main__':
    argc = len(sys.argv)
    argv = sys.argv
    k = 0


#    looking for help?
    if argc <= 2:
        helpmessage()
    else:
        for i in range(argc):
            if sys.argv[i] == '-help':
                helpmessage()


#   Some numbers setup
    T = 0
    g = 0
    M = 0
    Li = 0
    # Solar_Correction = [-61.3, -0.057, 0.0044]      # based on SNR50 err with solar 
    Solar_Correction = [0, 0, 0]       # added on 16 Feb'26
    Li_flag = False
    lines = []
    EWinf = []
    el = []
    io = []
    w = []
    dEW = []
    dEW_err = []
    T_old = np.array([])
    T_new = np.array([])
    logg_old = np.array([])
    logg_new = np.array([])
    M_old = np.array([])
    M_new = np.array([])
    sID = np.array([])
    T_Li = np.array([])
    logg_Li = np.array([])
    M_Li = np.array([])
    Li_ab = np.array([])

    # corr1 = "/home/christian/.config/sort_lines/params_correct2.dat"

    for i in range(argc):
        if argv[i] == '--Lithium' or argv[i] == '-l':
            Li_flag = True
            Li_file = argv[i+1]
            k += 2

    if Li_flag is False:
        pass
        # with open(corr1) as data:
        #     for line in data:
        #         if line.startswith('#'):
        #             continue
        #         T_old = np.append(T_old, float(line.split('    ')[0]))
        #         logg_old = np.append(logg_old, float(line.split('    ')[1]))
        #         M_old = np.append(M_old, float(line.split('    ')[2]))
        #         T_new = np.append(T_new, float(line.split('    ')[3]))
        #         logg_new = np.append(logg_new, float(line.split('    ')[4]))
        #         M_new = np.append(M_new, float(line.split('    ')[5]))
    else:
        pass
        # with open(Li_file) as data:
        #     for line in data:
        #         if line.startswith('#'):
        #             continue
        #         sID = np.append(sID, line.split()[0])
        #         T_Li = np.append(T_Li, float(line.split()[1]))
        #         logg_Li = np.append(logg_Li, float(line.split()[4]))
        #         M_Li = np.append(M_Li, float(line.split()[6]))
        #         Li_ab = np.append(Li_ab, float(line.split()[8]))

    for i in range(1 + k, argc):
        dat = sys.argv[i]
        dat2 = sys.argv[i].split('/')[-1]
        if dat2.startswith('Norm_'):
            dat2 = dat2.lstrip('Norm_')
        stacked_folder = '/Users/amondal/Downloads/PhD/STACKED_SPECTRA_10MAR26/'
        T_folder = dat2.split('g')[0]
        T = int(dat2.split('T')[1].split('g')[0])
        T_folder = 'T' + str(T)
        g_folder = 'g' + dat2.split('g')[1][0:2]

        # if 'm' in dat2:
        #     M_folder = 'm' + dat2.split('m')[1][0:3] 
        # if 'p' in dat2:
        #     M_folder = 'p' + dat2.split('p')[1][0:3] 
        # print(dat2)
        # print(T_folder, g_folder, M_folder)
        # sys.exit()
        filename = T_folder + 'g' +  dat2.split('g')[1].split('_')[0]+ '_1.fits'
        fitsfile = stacked_folder + T_folder + '/' + g_folder + '/'+ filename
        print(fitsfile)

        TEFF_MD = fits.getval(fitsfile, 'TEFF_MD', ext=0)
        LOGG_MD = fits.getval(fitsfile, 'LOGG_MD', ext=0)
        FEH_MD = fits.getval(fitsfile, 'FEH_MD', ext=0)

        print(TEFF_MD, LOGG_MD, FEH_MD)
        # sys.exit()


        # if dat2.startswith('Norm_'):
        #     dat2 = dat2.lstrip('Norm_')
#        Get the stellar parameters
        # if Li_flag is False:
        #     print(dat2.split('T')[1].split('g')[0])
        #     print(dat2.split('g')[1][:2])
        #     print(dat2.split('_')[-2][-2:])

        #     T = float(dat2.split('T')[1].split('g')[0])
        #     g = float(dat2.split('g')[1][:2])/10
        #     M = float(dat2.split('_')[-2][-3:])/100
            
        #     sign = dat2.split('_')[-2][-4:-3]

        #     if sign == 'm':
        #         M = -M 
        #     print('T=', T, 'g=', g , 'm=', M)  
        #     # sys.exit()
            
        # else:
        #     dat3 = dat2.split('EW')[0]
        #     Skip_switch = True
        #     for i in range(len(sID)):
        #         if dat3 == sID[i]:
        #             T = T_Li[i]
        #             g = logg_Li[i]
        #             M = M_Li[i]
        #             Li = Li_ab[i]
        #             Skip_switch = False
        #     if Skip_switch is True:
        #         continue
        # if Li_flag is False:
        #     if dat2.split('_')[-2][-3] == 'm':
        #         M = -1 * M
        #     for i in range(len(T_old)):
        #         if T == T_old[i] and g == logg_old[i] and M == M_old[i]:
        #             T = T_new[i]
        #             g = logg_new[i]
        #             M = M_new[i]
        #             continue

        T = TEFF_MD - Solar_Correction[0]
        g = LOGG_MD - Solar_Correction[1]
        M = FEH_MD - Solar_Correction[2]


#        Read the EW data:
        el, io, w, dEW, dEW_err = readEW(dat)

        for j in range(len(el)):
            if {'el': el[j], 'io': io[j], 'w': w[j]} not in lines:
                lines.append({'el': el[j], 'io': io[j], 'w': w[j]})
                EWinf.append([])

            lindex = np.argwhere([line == {'el': el[j], 'io': io[j],
                                           'w': w[j]} for line in lines])[0][0]
            EWinf[lindex].append({'T': T, 'g': g, 'M': M, 'dEW': dEW[j],
                                  'dEW_err': dEW_err[j], 'Li': Li, 'filename': filename})

    for i in range(len(lines)):
        printline(lines[i], EWinf[i], Li_switch=Li_flag)
