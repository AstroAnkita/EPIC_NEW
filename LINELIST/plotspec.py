#!/usr/bin/python

import numpy as np
from astropy.io import fits
import matplotlib.pyplot as plt
from matplotlib import cm
import astropy.io.fits as pyfits
import sys

# check for a command line argument
nargs = len(sys.argv) - 1
if (nargs==2):
    fbase = sys.argv[1]
    rvel = np.float(sys.argv[2])
else:
    print("Needs a fits file")
    print("e.g. plotspec.py foo.fits vel")
    sys.exit()

# read in line list
filename = "hermes.linelist.txt"
xlambda = np.loadtxt(filename, usecols=(2), unpack=True)

for specregion in range(3):

    hdulist = pyfits.open(fbase+str(specregion+1)+".fits")
    # get number of axes in the fits file
    naxes = hdulist[0].header['NAXIS']

    if naxes!=1:
        print("Number of axes is not 1")
        sys.exit()

    dataunit = 4

    # read length of axis1
    nx = hdulist[dataunit].header['NAXIS1']

    # read the data
    spectra = hdulist[dataunit].data

#    for i in range(len(spectra)):
#        print(i, spectra[i])

    norm = True

    ynorm = 1
    if norm is True:
        spectra = spectra/ynorm
        if specregion==0:
            ynorm = 0.60
        if specregion==1:
            ynorm = 0.75
        if specregion==2:
            ynorm = 0.64
            
    data = spectra # /ynorm/1.5

    plt.subplot(3,1,specregion+1)
    
    # wavelength scale
    cdelta1 = hdulist[dataunit].header['CDELT1']
    crval1 = hdulist[dataunit].header['CRVAL1']

    print(cdelta1, crval1)

    # set up wavelength scale
    wavelength = np.linspace(0,len(data),len(data))*cdelta1 + crval1

    wavelength = wavelength + wavelength*rvel/3E5

    # get stats of data: min, max, median and sigma
    datamax = np.max(data)
    datamin = np.min(data)
    median = np.median(data)
    sigma = np.std(data)
    print("data range =",datamin, datamax)
    print("median and sigma = ", median, sigma)
    plt.plot(wavelength,data,'b-',linewidth=1)
    plt.xlabel("Wavelength [Angstroms]")
    plt.ylabel("Normalised flux")

    for i in range(len(xlambda)):
        plt.plot((xlambda[i],xlambda[i]),(0.0,1.1),'k-',alpha=0.2)

    plt.xlim(np.min(wavelength),np.max(wavelength)) 
    plt.ylim(0.0,1.05) 

plt.show()

