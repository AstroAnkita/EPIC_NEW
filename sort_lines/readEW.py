# Importing
import numpy as np

# Read in the wavelengths of a linelist (assuming the Wavelenght to
# be at the 3rd position)


def readEW(EWfile):
    with open(EWfile) as EWlist:
        EWs = EWlist.readlines()
        w = np.zeros(len(EWs))
        el = np.chararray((len(EWs),), itemsize=6, unicode=True)
        io = np.zeros(len(EWs))
        dEW = np.zeros(len(EWs))
        dEW_err = np.zeros(len(EWs))

        for i in range(len(EWs)):
            if EWs[i].startswith(';') or EWs[i].startswith('#'):
                continue
            w[i] = EWs[i].split()[2]
            el[i] = EWs[i].split()[0]
            io[i] = EWs[i].split()[1]
            dEW[i] = float(EWs[i].split()[3]) - float(EWs[i].split()[5])
            dEW_err[i] = np.sqrt(np.square(float(EWs[i].split()[4])) +
                                 np.square(float(EWs[i].split()[6])))

    return el, io, w, dEW, dEW_err
