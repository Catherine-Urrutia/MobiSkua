MobiSkua for Windows
====================

Synteny figures of mobile genetic elements (phages, prophages, plasmids, IS and other MGEs).

Start
-----
1. Unzip MobiSkua-windows-x64.zip (right click > Extract All). Do not run it from inside the zip.
2. Open the MobiSkua folder and double-click MobiSkua.exe.
3. The first time, Windows may show "Windows protected your PC", because the app is not signed.
   Click "More info", then "Run anyway".

Nothing else needs to be installed: BLAST+ (for the homology bands and gene families) is in the
"blast" folder.

Try it
------
"Open project..." and choose a .mobiskua.json file in the "examples" folder, e.g.
examples\genomes\lambdoid_phages\lambdoid_example.mobiskua.json. Then press "Preview".
examples\README.md has step-by-step exercises.

Command line
------------
MobiSkua.exe is the window. For the command line (mobiskua ...), install MobiSkua with Python
as the project page explains.

Your own BLAST+
---------------
To use another BLAST+ installation, set the environment variable MOBISKUA_BLAST to the folder
holding blastn.exe, tblastx.exe, blastp.exe and makeblastdb.exe.

Licences
--------
MobiSkua: MIT licence (LICENSE.txt).
BLAST+ (NCBI): public domain (blast\BLAST_LICENSE.txt). Please cite:
Camacho C. et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10:421.
