#!/usr/bin/env python3
# Importing

import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.backends.backend_pdf
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import MultipleLocator, AutoMinorLocator
import scipy.odr
import scipy.optimize


# Help Message

def helpmessage():
    print('')
    print('A program to plot HERMES and HARPS spectra')
    print('')
    print('Usage: ', PROGNAME, '(Options) [output file]')
    print('')
    print('Options:  -help                Print this message.')
#    print('          -o --out out   Set an output name.')
    print('')
    sys.exit(3)


def least_squares(x, y):
    '''when you dont have errrors but also
    dont need an error for the fitted line'''
    gradient = ((np.mean(x*y) - np.mean(x) * np.mean(y))
                / (np.mean(x**2.) - np.mean(x)**2.))
    intercept = np.mean(y) - gradient * np.mean(x)
    residual = np.mean(np.abs(np.subtract(gradient * x + intercept, y)))
    return gradient, intercept, residual


# x = data[0] = Temperature 
# y = data[1] = logg
# z = data[2] = Metallicity

def hypersurfacelstsq(data, a1, a2, b1, b2, c1, c2, d1, e):
    x, y, z = data[0], data[1], data[2]
    return a1*x + a2*x*x + b1*y + b2*y*y + c1*z + c2*z*z + d1*z/x + e


def hypersurfacelstsq_Li(data, a, b1, b2, b3, c):
    x, Li = data[0], data[3]
    return a*x + b1*np.exp(b2*(Li - b3)) + c


def hypersurface(data, par):
    x = data[0]
    y = data[1]
    z = data[2]
    a1 = par[0]
    b1 = par[1]
    b2 = par[2]
    c1 = par[3]
#    c2 = par[4]
    d1 = par[4]
#    d2 = par[6]
    e = par[5]
    return a1*x + b1*y + b2*y*y + c1*z + d1*z/x + e


def hypersurface2(B, data):
    x = data[0]
    y = data[1]
    z = data[2]
    a1 = B[0]
#    a2 = B[1]
    b1 = B[1]
    b2 = B[2]
    c1 = B[3]
#    c2 = B[4]
    d1 = B[4]
#    d2 = B[6]
#    d3 = B[7]
    e = B[5]
#    return a1*x + a2*x*x + b1*y + b2*y*y + c1*z + c2*z*z \
#           + d1*z/x + d2*y*z + d3*y/x + e
    return a1*x + b1*y + b2*y*y + c1*z + d1*z/x + e


def hypersurface3(B, data):
    x = data[0]
    y = data[1]
    z = data[2]
    a1 = B[0]
    a2 = B[1]
    b1 = B[2]
    b2 = B[3]
    c1 = B[4]
    c2 = B[5]
    d1 = B[6]
    e = B[7]
    return a1*x + a2*x*x + b1*y + b2*y*y + c1*z + c2*z*z + d1*z/x + e


def myround(x, base=50):
    return base * round(x/base)


PROGNAME = sys.argv[0]
# def main():
if __name__ == '__main__':
    args = sys.argv[1:]
    argc = len(args)

    nrows = 0
    countarray = np.array([])
    throw_count = np.array([])
    create_new = True
    bot = 0.11
    top = 0.92
    rig = 0.75
    lef = 0.11
    Li_flag = False
    wsp = 0.0
    hsp = 0.0
    k = 0

#    looking for help?
    if not argc:
        helpmessage()
    else:
        for i in range(argc):
            if args[i] == '-help':
                helpmessage()

    # for i in range(argc):
    #     if args[i] == '--Lithium' or args[i] == '-l':
    #         Li_flag = True 
    #         k += 1


    Li_flag = False       # forcing it to be FALSE temporarily

    with open('Line_goodness.dat', 'w') as out_l:
        out_l.write('#file, np.std(fit_deviation), max(EW) - min(EW), np.std(fit_deviation) / (max(EW) - min(EW)), fit_median, fit_median / (max(EW) - min(EW))')
    out_l.close()


    with open('lineparams.dat', 'a') as out:
        out.write('#Elem Ion   Wave   a1(dT)         a1goodness      ' +
                  'a2(dT^2)       a2goodness     b1(dlogg)        b1g' +
                  'oodness       b2(dlogg^2)    b2goodness      c1(dFe' +
                  '_H)      c1goodness	 c2(dFe_H^2)    c2goodness    ' +
                  '   d1(mixed)           d1goodness	          off ' +
                  '           offgoodness   EW_std')

        out.write('\n')
        print('HEADER WRITTEN')

#       Some numbers setup
        for i in range(0 + k, argc):
            output1 = args[i].split('.')[0] + '.pdf'
            output2 = args[i].split('.')[0] + 'ana.pdf'
            output3 = 'paper_Fe_plot.pdf'
            output4 = 'Li_plot.pdf'
            print('OUTPUT FILES SETUP')

#            Switches (explained in help message)
#            for i in range(argc):
#                if sys.argv[i] == '--out' or sys.argv[i] == '-o':
#                    output  = sys.argv[i+1]
            if Li_flag is False:
                pdf1 = matplotlib.backends.backend_pdf.PdfPages(output1)
                pdf2 = matplotlib.backends.backend_pdf.PdfPages(output2)
                pdf3 = matplotlib.backends.backend_pdf.PdfPages(output3)
            else:
                pdf_Li = matplotlib.backends.backend_pdf.PdfPages(output4)

            file = args[i]
            print(file)

            file_root = file.split('/')[1]
            # temporarily added
            if 'I' not in file_root:
                print('I not in file_root')
                continue

            parts = file_root.split('I')
            if len(parts) < 2:
                print('len(parts)<2')
                continue

            print(parts[1][0:1])
            if not parts[1][0:1].isdigit():
                print('xxxxxxxxxxxx')
                continue
            # till here
            print('WE ARE HERE')
            
            x = np.array([], dtype='float64')
            y = np.array([], dtype='float64')
            z = np.array([], dtype='float64')
            Li_fe = np.array([], dtype='float64')
            Li = np.array([], dtype='float64')
            EW = np.array([], dtype='float64')
            dEW = np.array([], dtype='float64')
            print('EMPTY ARRYS READY!')

            file_root = file.split('/')[1]

            elem = '%-2s' % ''.join(j for j in file_root[:2] if not j.isdigit())
            print(file_root.split('I')[1][0])
            ion = int(file_root.split('I')[1][0])
            wave = float(file_root.split('I')[0][-5:]) / 10

            print(file_root)
            # sys.exit()
            print(elem, ion, wave)

            with open(file) as data:
                for line in data:
                    print('ANALYSING LINES', line)
                    # sys.exit()

                    if line.startswith('#') or \
                                       float(line.split('    ')[3]) > 30:
                        continue
                    if Li_flag is False:
                        x = np.append(x, float(line.split('    ')[0]))
                        # Temperature
                        y = np.append(y, float(line.split('    ')[1]))
                        # Surface gravity
                        z = np.append(z, float(line.split('    ')[2]))
                        # metallicity
                        EW = np.append(EW, float(line.split('    ')[3]))
                        dEW = np.append(dEW, float(line.split('    ')[4]))
                        print(len(x), len(y), len(z), len(EW), len(dEW))
                        print('DATA APPENDED')
                    else:
                        x = np.append(x, float(line.split('    ')[0]))
                        y = np.append(y, float(line.split('    ')[1]))
                        z = np.append(z, float(line.split('    ')[2]))
                        Li_fe = np.append(Li_fe, float(line.split('    ')[3]))
                        EW = np.append(EW, float(line.split('    ')[4]))
                        dEW = np.append(dEW, float(line.split('    ')[5]))
                    # Li = Li_fe + z + 1.05
            print('PROCESSING DATA IF len(EW)>10')
            print(EW, dEW)

            # dEW = dEW/100

            # sys.exit()
            if len(EW) > 10:
                initialParameters = [0.01, 1.0, 0.1, 10.0, 1000.0, -1]
                if Li_flag is False:
                    initialParameters2 = [0.01, 0.0001, 1.0, 0.1, 10.0, 0.1,
                                          1000.0, -1]

                    print('USING CURVE.FIT')

                    popt, pcov = scipy.optimize.curve_fit(
                            hypersurfacelstsq, [x, y, z], EW,
                            p0=initialParameters2, sigma=dEW)

                    lstsq = popt
                    lstsq_sig = np.sqrt(np.diag(pcov))

                    fit_deviation = hypersurfacelstsq([x, y, z], lstsq[0],
                                                      lstsq[1], lstsq[2],
                                                      lstsq[3], lstsq[4],
                                                      lstsq[5], lstsq[6],
                                                      lstsq[7]) - EW
                    fit_median = np.median(np.abs(fit_deviation))
                    print('fit_median=', fit_median)
                    # sys.exit()

                else:
                    b = ((-1, -100, 0, -2, -1000), (1, 0, np.inf, 2, 100))
                    initialParameters2 = [-0.01, -5.0, 10.0, 1.0, 40.0]
                    weight = np.ones_like(Li) + \
                        5 * np.exp(-np.square((x - 5650) / 100))
                    popt, pcov = scipy.optimize.curve_fit(
                            hypersurfacelstsq_Li, [x, y, z, Li], EW,
                            p0=initialParameters2, sigma=1/weight,
                            absolute_sigma=False, bounds=b)

                    lstsq = popt
                    lstsq_sig = np.sqrt(np.diag(pcov))

                    fit_deviation = hypersurfacelstsq_Li(
                            [x, y, z, Li], lstsq[0], lstsq[1], lstsq[2],
                            lstsq[3], lstsq[4]) - EW
                    fit_median = np.median(np.abs(fit_deviation))

                with open('Line_goodness.dat', 'a') as out_l:
                    print('APPENDING TO LINE_GOODNESS.DAT')
                    out_l.write(('{:>5s} {:>5.5f} {:>5.5f} {:>5.5f}' +
                                 ' {:>5.5f} {:>5.5f} \n').format(
                            file, np.std(fit_deviation), max(EW) - min(EW),
                            np.std(fit_deviation) / (max(EW) - min(EW)),
                            fit_median, fit_median / (max(EW) - min(EW))))

                del_ind = np.argwhere(
                        [np.abs(fd) > 3*fit_median for fd in fit_deviation])
                del_ind2 = np.argwhere(
                        [np.abs(fd) <= 3*fit_median for fd in fit_deviation])

                print(len(x), len(y), len(z), len(EW))
                x2 = np.delete(x, del_ind)
                y2 = np.delete(y, del_ind)
                z2 = np.delete(z, del_ind)
                # Li2 = np.delete(Li, del_ind)
                EW2 = np.delete(EW, del_ind)
                print(len(x2), len(y2), len(z2), len(EW2))
                


                x3 = np.delete(x, del_ind2)
                y3 = np.delete(y, del_ind2)
                z3 = np.delete(z, del_ind2)
                print(len(x3), len(y3), len(z3))
                

                with open('Thrown_away_lines.dat', 'a+') as analysis_file:
                    for a3, b3, c3 in zip(x3, y3, z3):
                        analysis_file.write(args[i].split('.')[0] + '    ' +
                                            str(a3) + '    ' + str(b3) +
                                            '    ' + str(c3) + '\n')

                        for k in range(len(countarray)):
                            if countarray[k][0] == a3 and \
                               countarray[k][1] == b3 and \
                               countarray[k][2] == c3:
                                throw_count[k] += 1.0
                                create_new = False
                                break
                            else:
                                create_new = True
                        if create_new is True:
                            countarray = np.append(countarray, [a3, b3, c3])
                            nrows += 1
                            countarray.shape = (nrows, 3)
                            throw_count = np.append(throw_count, 1.0)
                print('FINISHED PROCESSING THROWN AWAY LINES')
                

                if Li_flag is False:
                    print('FITTING HYPERSURFACE')
                    print(len(x2), len(y2), len(z2), len(EW2))
                    popt, pcov = scipy.optimize.curve_fit(
                            hypersurfacelstsq, [x2, y2, z2], EW2, p0=lstsq)
                    # changed EW to EW2, 17 Feb'26

                    lstsq = popt
                    lstsq_sig = np.sqrt(np.diag(pcov))

                    fit_std = np.std(hypersurfacelstsq([x2, y2, z2], lstsq[0],
                                                       lstsq[1], lstsq[2],
                                                       lstsq[3], lstsq[4],
                                                       lstsq[5], lstsq[6],
                                                       lstsq[7]) - EW2)

                    out.write('{:<2s}{:>5d}{:>11.1f} {:>11.12f} {:>11.12f} '
                              '{:>11.12f} {:>11.12f} {:>11.12f} {:>11.12f} '
                              '{:>11.12f} {:>11.12f} {:>11.12f} {:>11.12f} '
                              '{:>11.12f} {:>11.12f} {:>11.12f} {:>11.12f} '
                              '{:>11.12f} {:>11.12f} {:>11.12f}'.format(
                                      elem, ion, wave, lstsq[0], lstsq_sig[0],
                                      lstsq[1], lstsq_sig[1], lstsq[2],
                                      lstsq_sig[2], lstsq[3], lstsq_sig[3],
                                      lstsq[4], lstsq_sig[4], lstsq[5],
                                      lstsq_sig[5], lstsq[6], lstsq_sig[6],
                                      lstsq[7], lstsq_sig[7], fit_std))
                    out.write('\n')
                    print('FINISHED FITTING HYPERSURFACE AND COEFFICIENTS WRITTEN TO LINEPARAMS')
                   
                else:
                    weight2 = np.delete(weight, del_ind)
                    popt, pcov = scipy.optimize.curve_fit(
                            hypersurfacelstsq_Li, [x2, y2, z2, Li2], EW2,
                            p0=lstsq, sigma=1/weight2, absolute_sigma=True,
                            bounds=b)

                    lstsq = popt
                    lstsq_sig = np.sqrt(np.diag(pcov))

                    fit_std = np.std(hypersurfacelstsq_Li(
                            [x2, y2, z2, Li2], lstsq[0], lstsq[1], lstsq[2],
                            lstsq[3], lstsq[4]) - EW2)
                    out.write('{:<2s}{:>5d}{:>11.1f} {:>11.12f} {:>11.12f} '
                              '{:>11.12f} {:>11.12f} {:>11.12f} {:>11.12f} '
                              '{:>11.12f} {:>11.12f} {:>11.12f} {:>11.12f} '
                              '{:>11.12f} \n'.format(
                                      elem, ion, wave, lstsq[0], lstsq_sig[0],
                                      lstsq[1], lstsq_sig[1], lstsq[2],
                                      lstsq_sig[2], lstsq[3], lstsq_sig[3],
                                      lstsq[4], lstsq_sig[4], fit_std))
                if Li_flag is False:
                    print('FITTING HYPERSURFACE-2')
                    hypersur = scipy.odr.Model(hypersurface2)
                    mydata = scipy.odr.RealData([x, y, z], EW)
                    myodr = scipy.odr.ODR(mydata, hypersur,
                                          beta0=initialParameters)
                    myoutput = myodr.run()

                    print('FITTING HYPERSURFACE-3')
                    hypersur2 = scipy.odr.Model(hypersurface3)
                    mydata2 = scipy.odr.RealData([x, y, z], EW)
                    myodr2 = scipy.odr.ODR(mydata2, hypersur2,
                                           beta0=initialParameters2)
                    myoutput2 = myodr2.run()
                    print('FINISHED FITTING HYPERSURFACE 2 & 3')

            fontP = FontProperties()
            fontP.set_size('small')
            if Li_flag is False:
                g = min(y)
                print('CREATING PDF3 FOR ALL LINES')

                fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 8), sharex=True)
                fig.suptitle(r'Temperature dependance (M=0.0 dex)')
                fig.subplots_adjust(top=0.95)
                ax2.set_xlabel(r'Temperature[K]')
                # ax1.set_ylabel(r'$\delta$EW[m\mbox{\normalfont\AA}]')
                # ax2.set_ylabel(r'$\delta$EW[m\mbox{\normalfont\AA}]')
                ax1.set_ylabel(r'$\delta$EW [m$\AA$]')
                ax2.set_ylabel(r'$\delta$EW [m$\AA$]')
                # ax1.set_xlim(4200, 5200)
                # ax2.set_xlim(4200, 5200)
                ax1.xaxis.set_minor_locator(AutoMinorLocator())
                ax1.yaxis.set_minor_locator(AutoMinorLocator())
                ax2.xaxis.set_minor_locator(AutoMinorLocator())
                ax2.yaxis.set_minor_locator(AutoMinorLocator())

                # ax1.text(5550, 20, r'\Large $\log(g)=3.8$', color='blue')
                # ax1.text(5950, 12, r'\Large $\log(g)=4.2$', color='orange')
                # ax1.text(5850, -3, r'\Large $\log(g)=4.6$', color='green')

                # ax2.text(5420, 25, r'\Large ${[Fe/H]}=-0.5$',
                #          color='blue')
                # ax2.text(5320, 10, r'\Large ${[Fe/H]}=-0.3$',
                #          color='orange')
                # ax2.text(5150, -10, r'\Large ${[Fe/H]}=-0.1$',
                #          color='green')
                # ax2.text(5780, -8, r'\Large ${[Fe/H]}=0.1$',
                #          color='red')
                # ax2.text(5650, -25, r'\Large ${[Fe/H]}=0.3$',
                #          color='violet')

                fit = np.array([])
                weight = np.array([])

                while g <= max(y):
                    tstr = 'log(g)=' + str(round(g, 1))
                    print('tstr=', tstr)
                    if len(y[(z > -0.05) * (z < 0.05) *
                             (y > g - 0.05) * (y < g + 0.05)]) > 1:
                        x_i = x[(z > -0.05) * (z < 0.05) *
                                (y > g - 0.05) * (y < g + 0.05)]
                        y_i = EW[(z > -0.05) * (z < 0.05) *
                                 (y > g - 0.05) * (y < g + 0.05)]
                        x_sort = np.argsort(x_i)
                        x2_i = x2[(z2 > -0.05) * (z2 < 0.05) *
                                  (y2 > g - 0.05) * (y2 < g + 0.05)]
                        y2_i = EW2[(z2 > -0.05) * (z2 < 0.05) *
                                   (y2 > g - 0.05) * (y2 < g + 0.05)]
                        x2_sort = np.argsort(x2_i)

                        fit = ax1.plot(x_i[x_sort],
                                       hypersurfacelstsq([x_i[x_sort], g, 0.0],
                                                         lstsq[0], lstsq[1],
                                                         lstsq[2], lstsq[3],
                                                         lstsq[4], lstsq[5],
                                                         lstsq[6], lstsq[7]))
                        ax1.plot(x_i[x_sort], y_i[x_sort], 'o',
                                 color=fit[0].get_color())
                    g += 0.1

                M = min(z)

                fit = np.array([])
                weight = np.array([])

                while M <= max(z):
                    tstr = '[Fe/H]=' + str(round(M, 1))
                    print('tstr=', tstr)
                    if len(z[(z > M - 0.05) * (z < M + 0.05) *
                             (y > 4.55) * (y < 4.65)]) > 1:
                        x_i = x[(z > M - 0.05) * (z < M + 0.05) *
                                (y > 4.55) * (y < 4.65)]
                        y_i = EW[(z > M - 0.05) * (z < M + 0.05) *
                                 (y > 4.55) * (y < 4.65)]
                        x_sort = np.argsort(x_i)
                        x2_i = x2[(z2 > M - 0.05) * (z2 < M + 0.05) *
                                  (y2 > 4.55) * (y2 < 4.65)]
                        y2_i = EW2[(z2 > M - 0.05) * (z2 < M + 0.05) *
                                   (y2 > 4.55) * (y2 < 4.65)]
                        x2_sort = np.argsort(x2_i)


                        fit = ax2.plot(x_i[x_sort],
                                       hypersurfacelstsq([x_i[x_sort], 4.6, M],
                                                         lstsq[0], lstsq[1],
                                                         lstsq[2], lstsq[3],
                                                         lstsq[4], lstsq[5],
                                                         lstsq[6], lstsq[7]))
                        ax2.plot(x_i[x_sort], y_i[x_sort], 'o',
                                 color=fit[0].get_color())
                    M += 0.1
                    M = round(M, 1)

                # fig.subplots_adjust(left=0.2, right=0.995, bottom=0.08,
                #                      top=0.9975, wspace=wsp, hspace=hsp)

                # plt.show()
                # sys.exit()

                print('SAVING PDF3')
                pdf3.savefig(fig)
                plt.close(fig)      # close the figure
                # pdf3.close()        # close the PDF file

                # fig.clf()
                # plt.close()


                ##################################################
#                Const Temperature Metallicity plot
                g = min(y)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Metallicity dependance (T=4700 K)')
                ax.set_xlabel(r'Metallicity[dex]')
#                ax.set_ylabel(r'dEW[m\mbox{\normalfont\AA}]')
                ax.set_ylabel(r'$\delta$EW [m$\AA$]')

                fit = np.array([])
                weight = np.array([])

                while g <= max(y):
                    tstr = 'log(g)=' + str(round(g, 1))
                    tar_T = 4700
                    dTar_T = 50 
                    T_lo = tar_T - dTar_T
                    T_hi = tar_T + dTar_T
                    if len(y[(x > T_lo) * (x < T_hi) *
                             (y > g - 0.05) * (y < g + 0.05)]) > 1:
                        x_i = z[(x > T_lo) * (x < T_hi) *
                                (y > g - 0.05) * (y < g + 0.05)]
                        y_i = EW[(x > T_lo) * (x < T_hi) *
                                 (y > g - 0.05) * (y < g + 0.05)]
                        x_sort = np.argsort(x_i)
                        x2_i = z2[(x2 > T_lo) * (x2 < T_hi) *
                                  (y2 > g - 0.05) * (y2 < g + 0.05)]
                        y2_i = EW2[(x2 > T_lo) * (x2 < T_hi) *
                                   (y2 > g - 0.05) * (y2 < g + 0.05)]
                        x2_sort = np.argsort(x2_i)

                        fit = ax.plot(x_i[x_sort],
                                      hypersurfacelstsq([tar_T, g, x_i[x_sort]],
                                                        lstsq[0], lstsq[1],
                                                        lstsq[2], lstsq[3],
                                                        lstsq[4], lstsq[5],
                                                        lstsq[6], lstsq[7]),
                                      label='model ' + tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color(), label='spec ' + tstr)
#                        ax.plot(x2_i[x2_sort], y2_i[x2_sort], 'x',
#                                color=fit[0].get_color(), label=tstr, ms=20)
                    g += 0.1
                ax.axhline(0.0, color='black')
                ax.axvline(0.0, color='black')


#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                           prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Plotting Metallicity dependance (T=4700 K)')
                # plt.show()
                pdf1.savefig(fig)
                print('1: SAVED TO OUTPUT1=', output1)
                # fig.clf()
                plt.close(fig)
                # pdf1.close()             # added 19 Feb'26
                ##################################################
#                Const Surface Gravity Metallicity Plot
                T = min(x)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Metallicity dependance (log(g)=4.6 dex)')
                ax.set_xlabel(r'Metallicity[dex]')
                ax.set_ylabel(r'$\delta$EW [m$\AA$]')
#                ax.set_ylabel(r'dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while T <= max(x):
                    tstr = 'T=' + str(int(myround(T)))
                    if len(x[(x > T - 50) * (x < T + 50) *
                             (y > 4.55) * (y < 4.65)]) > 1:
                        x_i = z[(x > T - 50) * (x < T + 50) *
                                (y > 4.55) * (y < 4.65)]
                        y_i = EW[(x > T - 50) * (x < T + 50) *
                                 (y > 4.55) * (y < 4.65)]
                        x_sort = np.argsort(x_i)
                        x2_i = z2[(x2 > T - 50) * (x2 < T + 50) *
                                  (y2 > 4.55) * (y2 < 4.65)]
                        y2_i = EW2[(x2 > T - 50) * (x2 < T + 50) *
                                   (y2 > 4.55) * (y2 < 4.65)]
                        x2_sort = np.argsort(x2_i)

                        fit = ax.plot(x_i[x_sort],
                                      hypersurfacelstsq([T, 4.6, x_i[x_sort]],
                                                        lstsq[0], lstsq[1],
                                                        lstsq[2], lstsq[3],
                                                        lstsq[4], lstsq[5],
                                                        lstsq[6], lstsq[7]),
                                      label='model ' + tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color(), label='spec ' + tstr)
#                        ax.plot(x2_i[x2_sort], y2_i[x2_sort], 'x',
#                                color=fit[0].get_color(), label=tstr, ms=20)
                    T += 100
                ax.axhline(0.0, color='black')
                ax.axvline(0.0, color='black')


#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                          prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('PLotting Metallicity dependance (log(g)=4.6 dex)')
                # plt.show()
                pdf1.savefig(fig)
                print('2: SAVED TO OUTPUT1=', output1)
                # fig.clf()
                plt.close(fig)
                # pdf1.close()
                ##################################################
#                Const Temperature Surface Gravity Plot
                M = min(z)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Surface gravity dependance (T=4700 K)')
                ax.set_xlabel(r'log(g)')
                ax.set_ylabel(r'$\delta$EW [m$\AA$]')
#                ax.set_ylabel(r'dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while M <= max(z):
                    tstr = '[Fe/H]=' + str(round(M, 1))
                    tar_T = 4700
                    dTar_T = 50 
                    T_lo = tar_T - dTar_T
                    T_hi = tar_T + dTar_T
                    if len(z[(z > M - 0.05) * (z < M + 0.05) *
                             (x > T_lo) * (x < T_hi)]) > 1:
                        x_i = y[(z > M - 0.05) * (z < M + 0.05) *
                                (x > T_lo) * (x < T_hi)]
                        y_i = EW[(z > M - 0.05) * (z < M + 0.05) *
                                 (x > T_lo) * (x < T_hi)]
                        x_sort = np.argsort(x_i)
                        x2_i = y2[(z2 > M - 0.05) * (z2 < M + 0.05) *
                                  (x2 > T_lo) * (x2 < T_hi)]
                        y2_i = EW2[(z2 > M - 0.05) * (z2 < M + 0.05) *
                                   (x2 > T_lo) * (x2 < T_hi)]
                        x2_sort = np.argsort(x2_i)

                        fit = ax.plot(x_i[x_sort],
                                      hypersurfacelstsq([tar_T, x_i[x_sort], M],
                                                        lstsq[0], lstsq[1],
                                                        lstsq[2], lstsq[3],
                                                        lstsq[4], lstsq[5],
                                                        lstsq[6], lstsq[7]),
                                      label='model ' + tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color(), label='spec ' + tstr)
#                        ax.plot(x2_i[x2_sort], y2_i[x2_sort], 'x',
#                                color=fit[0].get_color(), label=tstr, ms=20)
                    M += 0.1
                    M = round(M, 1)
                ax.axhline(0.0, color='black')
                ax.axvline(4.6, color='black')

                # Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])

                # Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                          prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Plotting Surface gravity dependance (T=4700 K)')
                # plt.show()
                pdf1.savefig(fig)
                print('3: SAVED TO OUTPUT1=', output1)
                # fig.clf()
                plt.close(fig)
                # pdf1.close()
                ##################################################
#                Const Metallicity Surface Gravity Plot
                T = min(x)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Surface gravity dependance (M=0.0 dex)')
                ax.set_xlabel(r'log(g)')
                ax.set_ylabel(r'$\delta$EW [m$\AA$]')
#                ax.set_ylabel(r'dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while T <= max(x):
                    tstr = 'T=' + str(int(myround(T)))
                    if len(x[(x > T - 50) * (x < T + 50) *
                             (z > -0.05) * (z < 0.05)]) > 1:
                        x_i = y[(x > T - 50) * (x < T + 50) *
                                (z > -0.05) * (z < 0.05)]
                        y_i = EW[(x > T - 50) * (x < T + 50) *
                                 (z > -0.05) * (z < 0.05)]
                        x_sort = np.argsort(x_i)
                        x2_i = y2[(x2 > T - 50) * (x2 < T + 50) *
                                  (z2 > -0.05) * (z2 < 0.05)]
                        y2_i = EW2[(x2 > T - 50) * (x2 < T + 50) *
                                   (z2 > -0.05) * (z2 < 0.05)]
                        x2_sort = np.argsort(x2_i)

                        fit = ax.plot(x_i[x_sort],
                                      hypersurfacelstsq([T, x_i[x_sort], 0.0],
                                                        lstsq[0], lstsq[1],
                                                        lstsq[2], lstsq[3],
                                                        lstsq[4], lstsq[5],
                                                        lstsq[6], lstsq[7]),
                                      label='model ' + tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color(), label='spec ' + tstr)
#                        ax.plot(x2_i[x2_sort], y2_i[x2_sort], 'x',
#                                color=fit[0].get_color(), label=tstr, ms=20)
                    T += 100
                ax.axhline(0.0, color='black')
                # ax.axvline(4.6, color='black')


#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                          prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Plotting Surface gravity dependance (M=0.0 dex)')
                # plt.show()
                pdf1.savefig(fig)
                print('4: SAVED TO OUTPUT1=', output1)
                # fig.clf()
                plt.close(fig)
                # pdf1.close()
                ##################################################
#                Const Surface Gravity Temperature Plot
                M = min(z)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Temperature dependance (log(g)=4.6 dex)')
                ax.set_xlabel(r'Temperature[K]')
                ax.set_ylabel(r'$\delta$EW [m$\AA$]')
                # ax.set_ylabel(r'dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while M <= max(z):
                    tstr = '[Fe/H]=' + str(round(M, 1))
                    if len(z[(z > M - 0.05) * (z < M + 0.05) *
                             (y > 4.55) * (y < 4.65)]) > 1:
                        x_i = x[(z > M - 0.05) * (z < M + 0.05) *
                                (y > 4.55) * (y < 4.65)]
                        y_i = EW[(z > M - 0.05) * (z < M + 0.05) *
                                 (y > 4.55) * (y < 4.65)]
                        x_sort = np.argsort(x_i)
                        x2_i = x2[(z2 > M - 0.05) * (z2 < M + 0.05) *
                                  (y2 > 4.55) * (y2 < 4.65)]
                        y2_i = EW2[(z2 > M - 0.05) * (z2 < M + 0.05) *
                                   (y2 > 4.55) * (y2 < 4.65)]
                        x2_sort = np.argsort(x2_i)

                        fit = ax.plot(x_i[x_sort],
                                      hypersurfacelstsq([x_i[x_sort], 4.6, M],
                                                        lstsq[0], lstsq[1],
                                                        lstsq[2], lstsq[3],
                                                        lstsq[4], lstsq[5],
                                                        lstsq[6], lstsq[7]),
                                      label='model ' + tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color(), label='spec ' + tstr)
#                        ax.plot(x2_i[x2_sort], y2_i[x2_sort], 'x',
#                                color=fit[0].get_color(), label=tstr, ms=20)
                    M += 0.1
                    M = round(M, 1)
                # ax.axhline(0.0, color='black')
                # ax.axvline(5772.0, color='black')

#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                          prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Temperature dependance (log(g)=4.6 dex)')
                # plt.show()
                pdf1.savefig(fig)
                print('5: SAVED TO OUTPUT1=', output1)
                # fig.clf()
                plt.close(fig)
                # pdf1.close()
                ##################################################
#                Const Metallicity Temperature Plot
                g = min(y)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Temperature dependance (M=0.0 dex)')
                ax.set_xlabel(r'Temperature[K]')
                ax.set_ylabel(r'$\delta$EW [m$\AA$]')
                # ax.set_ylabel(r'dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while g <= max(y):
                    tstr = 'log(g)=' + str(round(g, 1))
                    if len(y[(z > -0.05) * (z < 0.05) *
                             (y > g - 0.05) * (y < g + 0.05)]) > 1:
                        x_i = x[(z > -0.05) * (z < 0.05) *
                                (y > g - 0.05) * (y < g + 0.05)]
                        y_i = EW[(z > -0.05) * (z < 0.05) *
                                 (y > g - 0.05) * (y < g + 0.05)]
                        x_sort = np.argsort(x_i)
                        x2_i = x2[(z2 > -0.05) * (z2 < 0.05) *
                                  (y2 > g - 0.05) * (y2 < g + 0.05)]
                        y2_i = EW2[(z2 > -0.05) * (z2 < 0.05) *
                                   (y2 > g - 0.05) * (y2 < g + 0.05)]
                        x2_sort = np.argsort(x2_i)

                        fit = ax.plot(x_i[x_sort],
                                      hypersurfacelstsq([x_i[x_sort], g, 0.0],
                                                        lstsq[0], lstsq[1],
                                                        lstsq[2], lstsq[3],
                                                        lstsq[4], lstsq[5],
                                                        lstsq[6], lstsq[7]),
                                      label='model ' + tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color(), label='spec ' + tstr)
#                        ax.plot(x2_i[x2_sort], y2_i[x2_sort], 'x',
#                                color=fit[0].get_color(), label=tstr, ms=20)
                    g += 0.1
                # ax.axhline(0.0, color='black')
                # ax.axvline(5772.0, color='black')

#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                          prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Temperature dependance (M=0.0 dex)')
                # plt.show()
                pdf1.savefig(fig)
                print('6: SAVED TO OUTPUT1=', output1)
                # fig.clf()
                plt.close(fig)
                pdf1.close()
                ##################################################
#                Analysis to determine how much better more parameter fits are.
#                Const Temperature Metallicity Plot
                g = min(y)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Metallicity dependance (T=4700 K)')
                ax.set_xlabel(r'Metallicity[dex]')
                ax.set_ylabel(r'fit vs model $\delta$EW [m$\AA$]')
                # ax.set_ylabel(r'fit vs model dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while g <= max(y):
                    tstr = 'log(g)=' + str(g)
                    tar_T = 4700
                    dTar_T = 50 
                    T_lo = tar_T - dTar_T
                    T_hi = tar_T + dTar_T
                    if len(y[(x > T_lo) * (x < T_hi) *
                             (y > g - 0.05) * (y < g + 0.05)]) > 1:
                        x_i = z[(x > T_lo) * (x < T_hi) *
                                (y > g - 0.05) * (y < g + 0.05)]
                        y_i = EW[(x > T_lo) * (x < T_hi) *
                                 (y > g - 0.05) * (y < g + 0.05)]
                        x_sort = np.argsort(x_i)

                        fit = ax.plot(x_i[x_sort], np.abs(np.subtract(
                                hypersurface([tar_T, g, x_i[x_sort]],
                                             myoutput.beta), y_i[x_sort])),
                                      label='6 par '+tstr)
                        ax.plot(x_i[x_sort], np.abs(np.subtract(hypersurface3(
                                myoutput2.beta, [tar_T, g, x_i[x_sort]]),
                                y_i[x_sort])), '--', color=fit[0].get_color(),
                                label='8 par '+tstr)
                    g += 0.1

#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])
                ax.axhline(fit_median)

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                          prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Metallicity dependance (T=4700 K)')
                # plt.show()
                pdf2.savefig(fig)
                print('1: SAVED TO OUTPUT1=', output2)
                # fig.clf()
                plt.close(fig)
                ##################################################
#                Const Surface Gravity Metallicity Plot
                T = min(x)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Metallicity dependance (log(g)=4.6 dex)')
                ax.set_xlabel(r'Metallicity[dex]')
                ax.set_ylabel(r'fit vs model $\delta$EW [m$\AA$]')
                # ax.set_ylabel(r'fit vs model dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while T <= max(x):
                    tstr = 'T=' + str(int(T))
                    if len(x[(x > T - 50) * (x < T + 50) *
                             (y > 4.55) * (y < 4.65)]) > 1:
                        x_i = z[(x > T - 50) * (x < T + 50) *
                                (y > 4.55) * (y < 4.65)]
                        y_i = EW[(x > T - 50) * (x < T + 50) *
                                 (y > 4.55) * (y < 4.65)]
                        x_sort = np.argsort(x_i)

                        fit = ax.plot(x_i[x_sort], np.abs(np.subtract(
                                hypersurface([T, 4.6, x_i[x_sort]],
                                             myoutput.beta), y_i[x_sort])),
                                      label='6 par '+tstr)
                        ax.plot(x_i[x_sort], np.abs(np.subtract(hypersurface3(
                                myoutput2.beta, [T, 4.6, x_i[x_sort]]),
                                y_i[x_sort])), '--', color=fit[0].get_color(),
                                label='8 par '+tstr)
                    T += 100


#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])
                ax.axhline(fit_median)

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                           prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Metallicity dependance (log(g)=4.6 dex)')
                # plt.show()
                pdf2.savefig(fig)
                print('2: SAVED TO OUTPUT1=', output2)
                # fig.clf()
                plt.close(fig)
                ##################################################
#                Const Temperature Surface Gravity Plot
                M = min(z)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Surface gravity dependance (T=4700 K)')
                ax.set_xlabel(r'log(g)')
                ax.set_ylabel(r'fit vs model $\delta$EW [m$\AA$]')
                # ax.set_ylabel(r'fit vs model dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while M <= max(z):
                    tstr = 'M=' + str(M)
                    tar_T = 4700
                    dTar_T = 50 
                    T_lo = tar_T - dTar_T
                    T_hi = tar_T + dTar_T
                    
                    if len(z[(z > M - 0.05) * (z < M + 0.05) *
                             (x > T_lo) * (x < T_hi)]) > 1:
                        x_i = y[(z > M - 0.05) * (z < M + 0.05) *
                                (x > T_lo) * (x < T_hi)]
                        y_i = EW[(z > M - 0.05) * (z < M + 0.05) *
                                 (x > T_lo) * (x < T_hi)]
                        x_sort = np.argsort(x_i)

                        fit = ax.plot(x_i[x_sort], np.abs(np.subtract(
                                hypersurface([tar_T, x_i[x_sort], M],
                                             myoutput.beta), y_i[x_sort])),
                                      label='6 par '+tstr)
                        ax.plot(x_i[x_sort], np.abs(np.subtract(hypersurface3(
                                myoutput2.beta, [tar_T, x_i[x_sort], M]),
                                y_i[x_sort])), '--', color=fit[0].get_color(),
                                label='8 par '+tstr)
                    M += 0.1
                    M = round(M, 1)

#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])
                ax.axhline(fit_median)

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                           prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Surface gravity dependance (T=4700 K)')
                # plt.show()
                pdf2.savefig(fig)
                print('3: SAVED TO OUTPUT1=', output2)
                # fig.clf()
                plt.close(fig)
                # pdf2.close()
                ##################################################
#                Const Metallicity Surface Gravity Plot
                T = min(x)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Surface gravity dependance (M=0.0 dex)')
                ax.set_xlabel(r'log(g)')
                ax.set_ylabel(r'fit vs model $\delta$EW [m$\AA$]')
                # ax.set_ylabel(r'fit vs model dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while T <= max(x):
                    tstr = 'T=' + str(int(T))
                    if len(x[(x > T - 50) * (x < T + 50) *
                             (z > -0.05) * (z < 0.05)]) > 1:
                        x_i = y[(x > T - 50) * (x < T + 50) *
                                (z > -0.05) * (z < 0.05)]
                        y_i = EW[(x > T - 50) * (x < T + 50) *
                                 (z > -0.05) * (z < 0.05)]
                        x_sort = np.argsort(x_i)

                        fit = ax.plot(x_i[x_sort], np.abs(np.subtract(
                                hypersurface([T, x_i[x_sort], 0.0],
                                             myoutput.beta), y_i[x_sort])),
                                      label='6 par '+tstr)
                        ax.plot(x_i[x_sort], np.abs(np.subtract(hypersurface3(
                                myoutput2.beta, [T, x_i[x_sort], 0.0]),
                                y_i[x_sort])), '--', color=fit[0].get_color(),
                                label='8 par '+tstr)
                    T += 100


#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])
                ax.axhline(fit_median)

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                           prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Surface gravity dependance (M=0.0 dex)')
                # plt.show()
                pdf2.savefig(fig)
                print('4: SAVED TO OUTPUT1=', output2)
                # fig.clf()
                plt.close(fig)
                # pdf2.close()
                ##################################################
#                Const Surface Gravity Temperature Plot
                M = min(z)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Temperature dependance (log(g)=4.6 dex)')
                ax.set_xlabel(r'Temperature[K]')
                ax.set_ylabel(r'fit vs model $\delta$EW [m$\AA$]')
                # ax.set_ylabel(r'fit vs model dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while M <= max(z):
                    tstr = 'M=' + str(M)
                    if len(z[(z > M - 0.05) * (z < M + 0.05) *
                             (y > 4.55) * (y < 4.65)]) > 1:
                        x_i = x[(z > M - 0.05) * (z < M + 0.05) *
                                (y > 4.55) * (y < 4.65)]
                        y_i = EW[(z > M - 0.05) * (z < M + 0.05) *
                                 (y > 4.55) * (y < 4.65)]
                        x_sort = np.argsort(x_i)

                        fit = ax.plot(x_i[x_sort], np.abs(np.subtract(
                                hypersurface([x_i[x_sort], 4.6, M],
                                             myoutput.beta), y_i[x_sort])),
                                      label='6 par '+tstr)
                        ax.plot(x_i[x_sort], np.abs(np.subtract(hypersurface3(
                                myoutput2.beta, [x_i[x_sort], 4.6, M]),
                                y_i[x_sort])), '--', color=fit[0].get_color(),
                                label='8 par '+tstr)
                    M += 0.1
                    M = round(M, 1)

#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])
                ax.axhline(fit_median)

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                           prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Temperature dependance (log(g)=4.6 dex)')
                # plt.show()
                pdf2.savefig(fig)
                print('5: SAVED TO OUTPUT1=', output2)
                # fig.clf()
                plt.close(fig)
                # pdf2.close()
                ##################################################
#                Const Metallicity Temperature Plot
                g = min(y)

                fig, ax = plt.subplots(1, 1)
                fig.suptitle(r'Temperature dependance (M=0.0 dex)')
                ax.set_xlabel(r'Temperature[K]')
                ax.set_ylabel(r'fit vs model $\delta$EW [m$\AA$]')
                # ax.set_ylabel(r'fit vs model dEW[m\mbox{\normalfont\AA}]')

                fit = np.array([])
                weight = np.array([])

                while g <= max(y):
                    tstr = 'log(g)=' + str(g)
                    if len(y[(z > -0.05) * (z < 0.05) *
                             (y > g - 0.05) * (y < g + 0.05)]) > 1:
                        x_i = x[(z > -0.05) * (z < 0.05) *
                                (y > g - 0.05) * (y < g + 0.05)]
                        y_i = EW[(z > -0.05) * (z < 0.05) *
                                 (y > g - 0.05) * (y < g + 0.05)]
                        x_sort = np.argsort(x_i)

                        fit = ax.plot(x_i[x_sort], np.abs(
                                np.subtract(hypersurface([x_i[x_sort], g, 0.0],
                                                         myoutput.beta),
                                            y_i[x_sort])), label='6 par '+tstr)
                        ax.plot(x_i[x_sort], np.abs(
                                np.subtract(hypersurface3(myoutput2.beta,
                                                          [x_i[x_sort], g,
                                                           0.0]),
                                            y_i[x_sort])), '--',
                                color=fit[0].get_color(),
                                label='8 par '+tstr)
                    g += 0.1

#                 Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95, box.height])
                ax.axhline(fit_median)

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                           prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                print('Temperature dependance (M=0.0 dex)')
                # plt.show()
                pdf2.savefig(fig)
                print('6: SAVED TO OUTPUT1=', output2)
                # fig.clf()
                plt.close(fig)
                pdf2.close()
##################################################
            else:
                T = min(x)
#            Const surface gravity and Metallicity Li-plot

                fig, ax = plt.subplots(1, 1)

                fit = np.array([])
                weight = np.array([])
                ax.set_xlabel(r'A(Li)')
                ax.set_ylabel(r'$\delta$ EW')
                ax.set_xlim(0.95, 3.2)
                ax.set_ylim(-79, 5)

                while T <= max(x):
                    tstr = r'$T_\\textrm{eff}$=' + str(int(myround(T)))
                    if len(y[(x > T - 50.0) * (x < T + 50.0) *
                             (y > 4.55) * (y < 4.65) *
                             (z > -0.05) * (z < 0.05)]) > 1:
                        x_i = Li[(x > T - 50.0) * (x < T + 50.0) *
                                 (y > 4.55) * (y < 4.65) *
                                 (z > -0.05) * (z < 0.05)]
                        y_i = EW[(x > T - 50.0) * (x < T + 50.0) *
                                 (y > 4.55) * (y < 4.65) *
                                 (z > -0.05) * (z < 0.05)]
                        x_sort = np.argsort(x_i)
                        x2_i = Li2[(x2 > T - 50.0) * (x2 < T + 50.0) *
                                   (y2 > 4.55) * (y2 < 4.65) *
                                   (z2 > -0.05) * (z2 < 0.05)]
                        y2_i = EW2[(x2 > T - 50.0) * (x2 < T + 50.0) *
                                   (y2 > 4.55) * (y2 < 4.65) *
                                   (z2 > -0.05) * (z2 < 0.05)]
                        x2_sort = np.argsort(x2_i)
                        x2_plt = np.linspace(0.9, 3.1, 25)

                        fit = ax.plot(x2_plt, hypersurfacelstsq_Li(
                                [T, 4.438, 0.0, x2_plt],
                                lstsq[0], lstsq[1], lstsq[2],
                                lstsq[3], lstsq[4]), label=tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color())
                    T += 100.0
                ax.axhline(0.0, color='black')
                ax.axvline(1.05, color='black')


##             Shrink current axis by 20%
#                box = ax.get_position()
#                ax.set_position([box.x0, box.y0, box.width * 0.95,
#                                 box.height])

#                 Put a legend to the right of the current axis
                ax.legend(loc='lower left', prop={'size': 16})
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                pdf_Li.savefig(fig)
                # fig.clf()
                plt.close(fig)
                # pdf.close()
##################################################
                g = min(y)
#               Const Temperature and Metallicity Li-plot

                fig, ax = plt.subplots(1, 1)

                fit = np.array([])
                weight = np.array([])
                ax.set_xlabel(r'A(Li)')
                ax.set_ylabel(r'$\delta$ EW')
                while g <= max(y):
                    tstr = 'log(g)=' + str(round(g, 1))
                    if len(y[(x > 5725.0) * (x < 5775.0) *
                             (y > g - 0.05) * (y < g + 0.05) *
                             (z > -0.05) * (z < 0.05)]) > 1:
                        x_i = Li[(x > 5725.0) * (x < 5775.0) *
                                 (y > g - 0.05) * (y < g + 0.05) *
                                 (z > -0.05) * (z < 0.05)]
                        y_i = EW[(x > 5725.0) * (x < 5775.0) *
                                 (y > g - 0.05) * (y < g + 0.05) *
                                 (z > -0.05) * (z < 0.05)]
                        x_sort = np.argsort(x_i)
                        x2_i = Li2[(x2 > 5725.0) * (x2 < 5775.0) *
                                   (y2 > g - 0.05) * (y2 < g + 0.05) *
                                   (z2 > -0.05) * (z2 < 0.05)]
                        y2_i = EW2[(x2 > 5725.0) * (x2 < 5775.0) *
                                   (y2 > g - 0.05) * (y2 < g + 0.05) *
                                   (z2 > -0.05) * (z2 < 0.05)]
                        x2_sort = np.argsort(x2_i)
                        x2_plt = np.linspace(0.9, 3.1, 25)

                        fit = ax.plot(x2_plt, hypersurfacelstsq_Li(
                                [5750, g, 0.0, x2_plt],
                                lstsq[0], lstsq[1], lstsq[2],
                                lstsq[3], lstsq[4]), label='model ' + tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color(),
                                label='spec ' + tstr)
                    g += 0.2
                ax.axhline(0.0, color='black')
                ax.axvline(1.05, color='black')


#               Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95,
                                 box.height])

#                 Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                          prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                pdf_Li.savefig(fig)
                # fig.clf()
                plt.close(fig)
                # pdf.close()
##################################################
#               Const Surface Gravity Metallicity Plot
                M = min(z)

                fig, ax = plt.subplots(1, 1)

                fit = np.array([])
                weight = np.array([])
                ax.set_xlabel(r'A(Li)')
                ax.set_ylabel(r'$\delta$ EW')

                while M <= max(z):
                    tstr = '[Fe/H]=' + str(round(M, 2))
                    if len(z[(x > 5725.0) * (x < 5775.0) *
                             (y > 4.3) * (y < 4.5) *
                             (z > M - 0.05) * (z < M + 0.05)]) > 1:
                        x_i = Li[(x > 5725.0) * (x < 5775.0) *
                                 (y > 4.3) * (y < 4.5) *
                                 (z > M - 0.05) * (z < M + 0.05)]
                        y_i = EW[(x > 5725.0) * (x < 5775.0) *
                                 (y > 4.3) * (y < 4.5) *
                                 (z > M - 0.05) * (z < M + 0.05)]
                        x_sort = np.argsort(x_i)
                        x2_i = Li2[(x2 > 5725.0) * (x2 < 5775.0) *
                                   (y2 > 4.3) * (y2 < 4.5) *
                                   (z2 > M - 0.05) * (z2 < M + 0.05)]
                        y2_i = EW2[(x2 > 5725.0) * (x2 < 5775.0) *
                                   (y2 > 4.3) * (y2 < 4.5) *
                                   (z2 > M - 0.05) * (z2 < M + 0.05)]
                        x2_sort = np.argsort(x2_i)
                        x2_plt = np.linspace(0.9, 3.1, 25)

                        fit = ax.plot(x2_plt, hypersurfacelstsq_Li(
                                        [5750, 4.438, M, x2_plt],
                                        lstsq[0], lstsq[1], lstsq[2],
                                        lstsq[3], lstsq[4]),
                                      label='model ' + tstr)
                        ax.plot(x_i[x_sort], y_i[x_sort], 'o',
                                color=fit[0].get_color(),
                                label='spec ' + tstr)
                    M += 0.1
                ax.axhline(0.0, color='black')
                ax.axvline(1.05, color='black')


#               Shrink current axis by 20%
                box = ax.get_position()
                ax.set_position([box.x0, box.y0, box.width * 0.95,
                                 box.height])

#               Put a legend to the right of the current axis
                ax.legend(loc='center left', bbox_to_anchor=(1, 0.5),
                          prop=fontP)
                fig.subplots_adjust(left=lef, right=rig, bottom=bot,
                                    top=top, wspace=wsp, hspace=hsp)

                pdf_Li.savefig(fig)
                # fig.clf()
                plt.close(fig)
                # pdf.close()
##################################################
    if Li_flag is False:
        pdf1.close()
        pdf2.close()
        pdf3.close()
    else:
        pdf_Li.close()

    

    # sys.exit()
    with open('Thrown_away_lines.dat', 'a+') as analysis_file:
        analysis_file.write('\n\n')

        print("countarray shape:", np.shape(countarray))
        print("countarray:", countarray)
        # sys.exit()

        throw_count = throw_count[np.argsort(countarray[:, 2])]
        countarray = countarray[np.argsort(countarray[:, 2])]
        throw_count = throw_count[np.argsort(countarray[:, 1])]
        countarray = countarray[np.argsort(countarray[:, 1])]
        throw_count = throw_count[np.argsort(countarray[:, 0])]
        countarray = countarray[np.argsort(countarray[:, 0])]

        for k in range(len(throw_count)):
            analysis_file.write(str(countarray[k]) + '    ' +
                                str(throw_count[k]) + '\n')
