#!/usr/bin/env python3
# -*- coding: utf-8 -*-


def printline(line, EWinf, Li_switch=False):
    """
    Prints one absorption line measured in different spectra.

    Parameters
    ----------
    line: Dictionary
        Contains the information about the line.
            el: Element of the absorption line
            io: Ionised or unionised line
            w: Wavelength of the line
    EWinf: Array-like
        Contains the information on Equivalent width and the target
        in dictionarys



    """

    output = 'LINE_FITS/' + str(line['el']) + str(int(line['w']*10)) + 'I' + \
        str(int(line['io'])) + '.dat'

    with open(output, 'w+') as out:
        if Li_switch is False:
            out.write('#T_Med   log(g)_Med    M_Med    dEW   dEW(err)   Filename \n')
            for EW in EWinf:
                out.write(str(EW['T']) + '    ' + str(EW['g']) + '    ' +
                          str(EW['M']) + '    ' + str(EW['dEW']) + '    ' +
                          str(EW['dEW_err']) + '     ' + str(EW['filename']) +'\n')
        else:
            out.write('#T       log(g)    M    Li    dEW\n')
            for EW in EWinf:
                out.write(str(EW['T']) + '    ' + str(EW['g']) + '    ' +
                          str(EW['M']) + '    ' + str(EW['Li']) + '    ' +
                          str(EW['dEW']) + '    ' + str(EW['dEW_err']) + '\n')
