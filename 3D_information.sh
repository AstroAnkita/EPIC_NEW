#!/bin/bash

basename=$0

if [ $# -lt 1 ]; then
    echo ""
    echo "Plot the EW Results of a twospec output using a gnuplot script"
    echo ""
    echo "Usage: $basename [vmag of SN]"
    echo ""
    exit 3
fi

# gstart=44
# gend=48
# tstart=4200
# tend=5200
# mstart=-5
# mend=5

gstart=42
gend=52
tstart=4250
tend=5250
mstart=-5
mend=3

vmag=$1
T=$tstart
g=$gstart
M=$mstart

#echo "#T g M Slope offset" > ../outputmag${1}.dat
while [ $T -lt $tend ]; do
    while [ $g -lt $gend ]; do
	while [ $M -lt $mend ]; do
	    if [ $M -lt 0 ]; then
		m=$(( -1*$M ))
		mstr=m0$(( -1*$M ))0
	    else
		m=$M
		mstr=p0${M}0
	    fi

		# if [ -e /Users/amondal/Downloads/PhD/EPIC_JULY/STACKED_SPECTRA_31DEC/T5100/g46/T5100g46p000_1.fits ]; then
		echo $T $g ${mstr}
	    if [ -e /Users/amondal/Downloads/PhD/STACKED_SPECTRA_10MAR26/T$T/g$g/T${T}g${g}${mstr}_1.fits ]; then
		echo /Users/amondal/Downloads/PhD/STACKED_SPECTRA_10MAR26/T$T/g$g/T${T}g${g}${mstr}_1.fits
		
#	    if [ -e ~/Christian-Chris/GALAH_median_spectra/T$T/g$g/T${T}g${g}${mstr}_1.csv ]; then
#		cp ~/Christian-Chris/GALAH_median_spectra/T$T/g$g/T${T}g${g}${mstr}_1.csv .
#		cp ~/Christian-Chris/GALAH_median_spectra/T$T/g$g/T${T}g${g}${mstr}_2.csv .
#		cp ~/Christian-Chris/GALAH_median_spectra/T$T/g$g/T${T}g${g}${mstr}_3.csv .
#		cp ~/Christian-Chris/GALAH_median_spectra/T$T/g$g/T${T}g${g}${mstr}_4.csv .

		for line_numb in {136..137};do 

			echo Running EPIC
			# /Users/amondal/Downloads/PhD/EPIC_JULY/Ankita_EPIC_material/EPIC.py --self --line_prep_plot $line_numb --stacked /Users/amondal/Downloads/PhD/EPIC_JULY/Eps_Indi/arms_output_new3/epsIndi_arm  /Users/amondal/Downloads/PhD/STACKED_SPECTRA_31DEC/T4700/g46/T4700g46m010_1.fits
			/Users/amondal/Downloads/PhD/EPIC_JULY/Ankita_EPIC_material/EPIC.py --self --line_prep_plot $line_numb --stacked /Users/amondal/Downloads/PhD/EPIC_JULY/Eps_Indi/arms_output_new3/epsIndi_arm  /Users/amondal/Downloads/PhD/STACKED_SPECTRA_10MAR26/T$T/g$g/T${T}g${g}${mstr}_
	    	# /Users/amondal/Downloads/PhD/EPIC_JULY/Ankita_EPIC_material/EPIC.py --self --stacked /Users/amondal/Downloads/PhD/EPIC_JULY/Eps_Indi/arms_output_new2/epsIndi_arm  /Users/amondal/Downloads/PhD/EPIC_JULY/Eps_Indi/arms_output_new2/epsIndi_arm
		done
		fi
	    
	    M=$(( $M+1 ))
	done
	M=$mstart
	g=$(( $g+1 ))
    done
    g=$gstart
    T=$(( $T+100 ))
done
