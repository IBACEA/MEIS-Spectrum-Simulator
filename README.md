# MEIS-Spectrum-Simulator
A software that calculates a MEIS energy spectrum for a two-dimensional sample.

## Code description
All the Following files must be present in the same directory:
			
- MEISV91.EXE       (the program to be executed)
- MEIS.DON          (a text file which describes the experiment and the sample)
- isotopes.DAT      (a file containing the natural isotops of each element)
- dEdxfp_He.DAT		(a file containing the stopping power of He in all elements)
- dEdxfp_H.DAT		(a file containing the stopping power of H in all elements)
- dEdxfp_D.DAT		(a file containing the stopping power of D in all elements)
- dEdxfp_C.DAT		(a file containing the stopping power of C in all elements)
- dEdxfp_N.DAT		(a file containing the stopping power of N in all elements)
- dEdxfp_O.DAT		(a file containing the stopping power of O in all elements)

### Input file description
#### MEISV91 opens an input text file "MEIS.DON" which describes the experiment and the sample:

- For each line in this file, the first 33 characters are treated as comments.
- The code processes the information starting from the 34th character of each line.
- If you increase the length of the comment section, the code returns an error.

#### The 10 first lines describe the MEIS experiment as follows:
 
    Incident particle (N,O,He,C,D,H)   He         (ion employed in the experiment)
    Incident ion energy        (keV)   100.0      (ion Energy, minimum Energy is 10 keV, maximum Energy is 2500 keV)
    Background noise level             0.0        (if necessary, increasing this value introduces a background noise in the simulation)
    Horizontal detector angle  (deg)   90.0       (scattering angle, position of the detector with respect to the incident ion beam)
    Horizontal target angle    (deg)   45.0       (angular tilt of the sample in the ion beam/detector plane)
                                                  (a positive value indicates that the sample is tilted toward the detector)
    Vertical target angle      (deg)   3.0        (angular tilt of the sample off the ion beam/detector plane)
    Detector resolution          (%)   0.35       (the energy resolution of the detector as a % of beam energy)
    Thickness of a slice        (nm)   0.25       (thickness of the slice employed to calculate the stopping power in all the layers)
                                                  (a small value increases the calculation time)
    Charge fraction Correction (Y/N)   Y          (Y or N to introduce a charge fraction of the scattered particules correction)
    Generation of subspectra   (Y/N)   Y  	      (Y or N to generate all the subspectra of each elements in each layers)

#### Line 11 indicates the considered number of layer in the sample (the substrate is also considered as a layer)
 
    Number of layers in sample         4  

#### Starting at line 12, there is a series of 5 lines for each of the layers under consideration:

    Element symbols in layer      01   Te Se     (symbols of the elements present in the layer from Z=1 to Z=95 max)
    Composition                        0.5 0.5   (the stoechiometry of each element)
    Density                  (g/cm3)   6.4       (the density of the layer expressed in g/cm3 unit)
    Thickness of layer          (nm)   0.1216    (the thickness of the layer expressed in nanometer)
    Channeling coefficient       (%)   100       (a channeling coefficient in %, 100 for a random Spectrum or less for a channeled one)

### Output file description
MEISV91 generates:

- an output text file "MEIS-full-spectrum.TXT" which corresponds to the MEIS simulated spectrum
- a short simulation report "MEIS-report.TXT"
- subspectra of each element in the sample "MEIS-LayerXX-ElemYY.TXT"


## Compilation instructions
### Platform

             Free Pascal IDE for Win32
             Target CPU: i386
             Version 1.0.12 2021/05/15
             (Compiler Version 3.2.2)

             Download: https://www.freepascal.org/download.html

### Procedure
- Please download the Free Pascal Compiler from the above link.
- Once launched the compiler, load the source file called MEISV91.PAS.
- Clic on the 'RUN' button to compile and execute the code.

## Credits
  Author:

             Denis Jalabert
             UGA, CEA, IRIG-MEM
             denis.jalabert@cea.fr
			 
  Modified:

             December 3, 2026
