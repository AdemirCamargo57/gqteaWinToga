
class AtomicData:
    atomic_masses = {
        "H": 1.00784,   # Hydrogen
        "He": 4.002602, # Helium
        "Li": 6.94,     # Lithium
        "Be": 9.0122,   # Beryllium
        "B": 10.81,     # Boron
        "C": 12.011,    # Carbon
        "N": 14.007,    # Nitrogen
        "O": 15.999,    # Oxygen
        "F": 18.998,    # Fluorine
        "Ne": 20.180,   # Neon
        "Na": 22.990,   # Sodium
        "Mg": 24.305,   # Magnesium
        "Al": 26.982,   # Aluminium
        "Si": 28.085,   # Silicon
        "P": 30.9738,   # Phosphorus
        "S": 32.06,     # Sulfur
        "Cl": 35.45,    # Chlorine
        "Ar": 39.95,    # Argon
        "K": 39.098,    # Potassium
        "Ca": 40.078,   # Calcium
        "Sc": 44.956,   # Scandium
        "Ti": 47.867,   # Titanium
        "V": 50.9415,   # Vanadium
        "Cr": 51.9961,  # Chromium
        "Mn": 54.938,   # Manganese
        "Fe": 55.845,   # Iron
        "Co": 58.933,   # Cobalt
        "Ni": 58.693,   # Nickel
        "Cu": 63.546,   # Copper
        "Zn": 65.38,    # Zinc
        "Ga": 69.723,   # Gallium
        "Ge": 72.63,    # Germanium
        "As": 74.9216,  # Arsenic
        "Se": 78.971,   # Selenium
        "Br": 79.904,   # Bromine
        "Kr": 83.798,   # Krypton
        "Rb": 85.468,   # Rubidium
        "Sr": 87.62,    # Strontium
        "Y": 88.906,    # Yttrium
        "Zr": 91.224,   # Zirconium
        "Nb": 92.906,   # Niobium
        "Mo": 95.95,    # Molybdenum
        "Tc": 98,       # Technetium
        "Ru": 101.07,   # Ruthenium
        "Rh": 102.91,   # Rhodium
        "Pd": 106.42,   # Palladium
        "Ag": 107.87,   # Silver
        "Cd": 112.41,   # Cadmium
        "In": 114.82,   # Indium
        "Sn": 118.71,   # Tin
        "Sb": 121.76,   # Antimony
        "Te": 127.6,    # Tellurium
        "I": 126.90,    # Iodine
        "Xe": 131.29,   # Xenon
        "Cs": 132.91,   # Cesium
        "Ba": 137.33,   # Barium
        "La": 138.91,   # Lanthanum
        "Ce": 140.12,   # Cerium
        "Pr": 140.91,   # Praseodymium
        "Nd": 144.24,   # Neodymium
        "Pm": 145,      # Promethium
        "Sm": 150.36,   # Samarium
        "Eu": 151.96,   # Europium
        "Gd": 157.25,   # Gadolinium
        "Tb": 158.93,   # Terbium
        "Dy": 162.50,   # Dysprosium
        "Ho": 164.93,   # Holmium
        "Er": 167.26,   # Erbium
        "Tm": 168.93,   # Thulium
        "Yb": 173.05,   # Ytterbium
        "Lu": 174.97,   # Lutetium
        "Hf": 178.49,   # Hafnium
        "Ta": 180.95,   # Tantalum
        "W": 183.84,    # Tungsten
        "Re": 186.21,   # Rhenium
        "Os": 190.23,   # Osmium
        "Ir": 192.22,   # Iridium
        "Pt": 195.08,   # Platinum
        "Au": 196.97,   # Gold
        "Hg": 200.59,   # Mercury
        "Tl": 204.38,   # Thallium
        "Pb": 207.2,    # Lead
        "Bi": 208.98,   # Bismuth
        "Po": 209,      # Polonium
        "At": 210,      # Astatine
        "Rn": 222,      # Radon
        "Fr": 223,      # Francium
        "Ra": 226,      # Radium
        "Ac": 227,      # Actinium
        "Th": 232.04,   # Thorium
        "Pa": 231.04,   # Protactinium
        "U": 238.03,    # Uranium
        "Np": 237,      # Neptunium
        "Pu": 244,      # Plutonium
        "Am": 243,      # Americium
        "Cm": 247,      # Curium
        "Bk": 247,      # Berkelium
        "Cf": 251,      # Californium
        "Es": 252,      # Einsteinium
        "Fm": 257,      # Fermium
        "Md": 258,      # Mendelevium
        "No": 259,      # Nobelium
        "Lr": 262,      # Lawerencium
        "Rf": 267,      # Rutherfordium
        "Db": 270,      # Dubnium
        "Sg": 271,      # Seaborgium
        "Bh": 274,      # Bohrium
        "Hs": 277,      # Hassium
        "Mt": 278,      # Meitnerium
        "Ds": 281,      # Darmstadtium
        "Rg": 282,      # Roentgenium
        "Cn": 285,      # Copernicium
        "Nh": 286,      # Nihonium
        "Fl": 289,      # Flerovium
        "Mc": 290,      # Moscovium
        "Lv": 293,      # Livermorium
        "Ts": 294,      # Tennessine
        "Og": 294,      # Oganesson
    }
    atomic_numbers = {
        "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Ne": 10,
        "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18,
        "K": 19, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25, "Fe": 26,
        "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Ga": 31, "Ge": 32, "As": 33, "Se": 34,
        "Br": 35, "Kr": 36, "Rb": 37, "Sr": 38, "Y": 39, "Zr": 40, "Nb": 41, "Mo": 42,
        "Tc": 43, "Ru": 44, "Rh": 45, "Pd": 46, "Ag": 47, "Cd": 48, "In": 49, "Sn": 50,
        "Sb": 51, "Te": 52, "I": 53, "Xe": 54, "Cs": 55, "Ba": 56, "La": 57, "Ce": 58,
        "Pr": 59, "Nd": 60, "Pm": 61, "Sm": 62, "Eu": 63, "Gd": 64, "Tb": 65, "Dy": 66,
        "Ho": 67, "Er": 68, "Tm": 69, "Yb": 70, "Lu": 71, "Hf": 72, "Ta": 73, "W": 74,
        "Re": 75, "Os": 76, "Ir": 77, "Pt": 78, "Au": 79, "Hg": 80, "Tl": 81, "Pb": 82,
        "Bi": 83, "Po": 84, "At": 85, "Rn": 86, "Fr": 87, "Ra": 88, "Ac": 89, "Th": 90,
        "Pa": 91, "U": 92, "Np": 93, "Pu": 94, "Am": 95, "Cm": 96, "Bk": 97, "Cf": 98,
        "Es": 99, "Fm": 100, "Md": 101, "No": 102, "Lr": 103, "Rf": 104, "Db": 105,
        "Sg": 106, "Bh": 107, "Hs": 108, "Mt": 109, "Ds": 110, "Rg": 111, "Cn": 112,
        "Nh": 113, "Fl": 114, "Mc": 115, "Lv": 116, "Ts": 117, "Og": 118
    }

    lang = {"C":"P","O":"P","H":"S","N":"P",
            "Ca":"D","P":"D","Fe":"D","F":"P","S":"P",
            "Cl":"D","Br":"D","I":"D"}

    # Covalent radii in Angstrom (Cordero et al., Dalton Trans. 2008, 2832).
    # Used by molecularSketch (to tell whether an element can be placed at all)
    # and by molecularPreOptimizer (reference bond lengths). An element that is
    # absent here cannot be pre-optimized, and validation says so by name.
    covalent_radii = {
        "H": 0.31, "He": 0.28,
        "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
        "F": 0.57, "Ne": 0.58,
        "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05,
        "Cl": 1.02, "Ar": 1.06,
        "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
        "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
        "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16,
        "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75, "Nb": 1.64, "Mo": 1.54,
        "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
        "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40,
        "Cs": 2.44, "Ba": 2.15,
        "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98,
        "Eu": 1.98, "Gd": 1.96, "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89,
        "Tm": 1.90, "Yb": 1.87, "Lu": 1.87,
        "Hf": 1.75, "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
        "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Tl": 1.45, "Pb": 1.46, "Bi": 1.48,
        "Po": 1.40, "At": 1.50, "Rn": 1.50,
        "Fr": 2.60, "Ra": 2.21, "Ac": 2.15, "Th": 2.06, "Pa": 2.00, "U": 1.96,
        "Np": 1.90, "Pu": 1.87, "Am": 1.80, "Cm": 1.69,
    }

    # Typical maximum valence, as a sum of bond orders. Exceeding it is a
    # warning in the molecular design tool, never an error: unusual valences
    # are chemically real, and the tool does not police what the user draws.
    # An element absent here is never warned about (transition metals, where a
    # single "typical" valence would be meaningless).
    max_valence = {
        "H": 1, "He": 0,
        "Li": 1, "Be": 2, "B": 3, "C": 4, "N": 3, "O": 2, "F": 1, "Ne": 0,
        "Na": 1, "Mg": 2, "Al": 3, "Si": 4, "P": 5, "S": 6, "Cl": 1, "Ar": 0,
        "K": 1, "Ca": 2, "Ga": 3, "Ge": 4, "As": 5, "Se": 6, "Br": 1, "Kr": 0,
        "Rb": 1, "Sr": 2, "In": 3, "Sn": 4, "Sb": 5, "Te": 6, "I": 1, "Xe": 6,
        "Cs": 1, "Ba": 2, "Tl": 3, "Pb": 4, "Bi": 5, "At": 1, "Rn": 2,
    }

    # Valence electrons (main-group number), used by molecularPreOptimizer to
    # count lone pairs and so derive a VSEPR steric number: it is what makes
    # water bend rather than come out linear, since oxygen's two lone pairs
    # matter as much as its two bonds. Transition metals are absent on purpose;
    # for them the optimizer falls back to counting bonds only.
    valence_electrons = {
        "H": 1, "He": 2,
        "Li": 1, "Be": 2, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7, "Ne": 8,
        "Na": 1, "Mg": 2, "Al": 3, "Si": 4, "P": 5, "S": 6, "Cl": 7, "Ar": 8,
        "K": 1, "Ca": 2, "Ga": 3, "Ge": 4, "As": 5, "Se": 6, "Br": 7, "Kr": 8,
        "Rb": 1, "Sr": 2, "In": 3, "Sn": 4, "Sb": 5, "Te": 6, "I": 7, "Xe": 8,
        "Cs": 1, "Ba": 2, "Tl": 3, "Pb": 4, "Bi": 5, "Po": 6, "At": 7, "Rn": 8,
    }

    # Highest bond order an element takes part in, used to cap the
    # click-to-raise bond-order cycle in the molecular design tool. The cap for
    # a bond is the lower of its two elements, so O-H stays single while C=O
    # reaches double and C#C reaches triple. Absent means no cap below triple.
    max_bond_order = {
        "H": 1, "F": 1, "Cl": 1, "Br": 1, "I": 1, "At": 1,
        "Li": 1, "Na": 1, "K": 1, "Rb": 1, "Cs": 1, "Fr": 1,
        "Be": 1, "Mg": 1, "Ca": 1, "Sr": 1, "Ba": 1, "Ra": 1,
        "He": 1, "Ne": 1, "Ar": 1, "Kr": 1, "Xe": 1, "Rn": 1,
        "O": 2, "S": 2, "Se": 2, "Te": 2,
    }

    # Van der Waals radii in Angstrom: Bondi, J. Phys. Chem. 1964, 68, 441,
    # completed for main-group elements by Mantina et al., J. Phys. Chem. A
    # 2009, 113, 5806. The ESP surface tool uses them only to start its grid
    # box (atoms +/- 1.7 r_vdW, as Multiwfn does); the box then grows until
    # the density on every face is below a tenth of the isovalue, so a rough
    # or missing radius costs time, never accuracy. Absent elements use
    # DEFAULT_VDW_RADIUS.
    vdw_radii = {
        "H": 1.20, "He": 1.40,
        "Li": 1.82, "Be": 1.53, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52,
        "F": 1.47, "Ne": 1.54,
        "Na": 2.27, "Mg": 1.73, "Al": 1.84, "Si": 2.10, "P": 1.80, "S": 1.80,
        "Cl": 1.75, "Ar": 1.88,
        "K": 2.75, "Ca": 2.31, "Ni": 1.63, "Cu": 1.40, "Zn": 1.39,
        "Ga": 1.87, "Ge": 2.11, "As": 1.85, "Se": 1.90, "Br": 1.85, "Kr": 2.02,
        "Rb": 3.03, "Sr": 2.49, "Pd": 1.63, "Ag": 1.72, "Cd": 1.58,
        "In": 1.93, "Sn": 2.17, "Sb": 2.06, "Te": 2.06, "I": 1.98, "Xe": 2.16,
        "Cs": 3.43, "Ba": 2.68, "Pt": 1.72, "Au": 1.66, "Hg": 1.55,
        "Tl": 1.96, "Pb": 2.02, "Bi": 2.07, "Po": 1.97, "At": 2.02, "Rn": 2.20,
        "Fr": 3.48, "Ra": 2.83, "U": 1.86,
    }
    DEFAULT_VDW_RADIUS = 2.00

    # Neutral-atom ground configurations (NIST Atomic Spectra Database) where
    # they differ from Madelung (n + l) filling, up to uranium: {symbol:
    # {(n, l): electrons}}, overriding only the shells listed (0 empties one).
    # The USPP generator's computed starter builds its shell list from these.
    ground_state_exceptions = {
        "Cr": {(3, 2): 5, (4, 0): 1},
        "Cu": {(3, 2): 10, (4, 0): 1},
        "Nb": {(4, 2): 4, (5, 0): 1},
        "Mo": {(4, 2): 5, (5, 0): 1},
        "Ru": {(4, 2): 7, (5, 0): 1},
        "Rh": {(4, 2): 8, (5, 0): 1},
        "Pd": {(4, 2): 10, (5, 0): 0},
        "Ag": {(4, 2): 10, (5, 0): 1},
        "La": {(4, 3): 0, (5, 2): 1},
        "Ce": {(4, 3): 1, (5, 2): 1},
        "Gd": {(4, 3): 7, (5, 2): 1},
        "Pt": {(5, 2): 9, (6, 0): 1},
        "Au": {(5, 2): 10, (6, 0): 1},
        "Ac": {(5, 3): 0, (6, 2): 1},
        "Th": {(5, 3): 0, (6, 2): 2},
        "Pa": {(5, 3): 2, (6, 2): 1},
        "U": {(5, 3): 3, (6, 2): 1},
    }

class Fonts:
    font_1 = {'color':  'darkred','weight': 'normal','size': 16}
    font_2 = {'color':  'darkred','weight': 'normal','size': 12}


class HelpGqteaWin:
    help_cpmd_input = f"""
STEPS TO FOLLOW TO GENERATE CPMD INPUT FILES:
1. Enter a 'Prefix file name' to be used for your generated input files (e.g., VitC).
2. Input the 'Total charge on the system' (e.g., 0).
3. Define the 'Periodic box parameters' by providing a, b, c, cosα, cosβ, and cosγ 
   separated by white space.
4. Input the 'Energy Cutoff (Ry)' (e.g., 25).
5. Input the 'Dual for ρ expansion' in planewaves (e.g., 8).
6. Select the appropriate 'Cell symmetry' from the dropdown menu 
   (e.g., 1 - CUBIC a=b=c α=β=γ=90°).
7. Click the 'Browse' button to select your starting molecular geometry file 
   in xyz format.

Here is an example input file in .xyz format:

5
Comment line or blank line
P     0.112   -0.092    0.064  
O     0.112    1.475   -0.490  
O     1.470   -0.876   -0.490  
O    -1.246   -0.876   -0.490  
O     0.112   -0.092    1.727

This file contains five atoms, with the first line indicating this number. 
The following lines specify the atom type and its position in Cartesian coordinates. 
Any comments or blank lines can be added, and they will be ignored by the program.
By filling out these fields and providing a valid .xyz file, you can successfully 
generate CPMD input files for your simulations.
"""
   
    help_collision = f"""
Steps to follow to set up initial velocity in collision molecular dynamics:

1 - Make sure you have the GEOMETRY.xyz file from the CPMD run.
2 - Load the GEOMETRY.xyz file into gqteaWin by pressing open file button. 
3 - Fill in all the entry boxes on the control panel.
4 - Press the "Exec" button to create the new GEOMETRY file with the 
    initial velocity of the attack molecule pointing in the direction 
    of the target position.

There is no direct way to study molecular collisions using the CPMD program. 
Therefore, some additional procedures are necessary to simulate the collisions. 
The following steps should be followed when studying collision simulations:

1 - Generate the system input using GaussView.
2 - Generate the CPMD input using the gqteaWin program.
3 - Run one step of the dynamics using CPMD.
4 - Download the GEOMETRY.xyz file generated by CPMD.
5 - Using the GEOMETRY.xyz file and the gqteaWin program, generate a new GEOMETRY 
    (Collision-GEOMETRY) file with an initial velocity chosen 
    for the attack molecule in the direction 
    of the chosen molecular target.
6 - Delete the old GEOMETRY file and rename Collision-GEOMETRY to GEOMETRY 
    and restart the CPMD calculation with the new GEOMETRY file by using 
    the GEOFILE keyword. This keyword is important because otherwise, the calculation would be 
    restarted from the old velocities stored in the RESTART.1 file.

    Restart cpmd.x with the following keywords:
    RESTART WAVEFUNCTION COORDINATES VELOCITIES GEOFILE LATEST

7 - Therefore, The attack molecule will have the kinetic energy previously stipulated 
    for the collision. 
8 - The trajectory can be visualized using the Visual Molecular Dynamics (VMD) software, 
    and the data analysis can be carried out using the gqteaWin program.
    
"""

    main_window = f"""
                        

                *********************************************
                * MAIN CONTRIBUTORS                         
                * Ademir J. CAMARGO      ajc@ueg.br             
                * Valter H. C. SILVA     fatioleg@ueg.br        
                * Solemar S. OLIVEIRA     solemar@ueg.br         
                * Hamilton B. NAPOLITANO   hamilton@ueg.br        
                * Luciano RIBEIRO         lribeiro@ueg.br        
                * Flávio O. Sanches      flavio.neto@ifg.edu.br 
                *********************************************
                
The gqteaWin provides tools to help analyze the results of the 
molecular dynamics run. The following features and applications 
are now available:

1. Geometry Analysis:
   . Bond length analysis
   . Bond angle analysis
   . Dihedral angle analysis
   . Hydrogen bond analysis
2. Structural
   . Radial distribution function
   . Mean Residence Time
   . Autocorrelation function
   . Solvent box
   . Solvent box with a single solute
   . Mixtures of two solvents and solute

3. CPMD:
    . cpmd inputs
        - Wave function optimization
        - Equilibration
        - Simulation for production
    . Select frames and create Gaussian inputs
    . Surface Hopping inputs
        - Spectra 
        - Excited-state molecular dynamics simulation
    . Molecular collision with initial velocity setup
    . Energy plots

4. Tools:
    . Remote access to a server
    . 3D visualization of the molecule
    . Coordinate transformation

"""
    
    minFframesSelection = f"""This application allows users to extract frames from molecular
    dynamics trajectory files in which the bond length between two selected atoms falls 
    within a user-defined interval. To use it, enter the minimum and maximum bond lengths, 
    specify the indices of the two atoms, and select the trajectory file in XYZ format. 
    After clicking “Extract Frames”, the program analyzes the trajectory and saves all 
    frames that satisfy the bond-length criterion to a new file in the same directory as the input file.

To select frames around the minimum Helmholtz free energy, follow the procedure below:

1. Perform a bond length analysis for the two atoms of interest by navigating to:
   Geometry → Bond Length Analysis
2. From the resulting Helmholtz free energy plot, identify the bond length corresponding to the minimum Helmholtz free energy.
3. Define a bond-length interval around this minimum value. For example, if the minimum 
   free energy occurs at a bond length of 1.5 Å, you may choose a range of 1.5±0.1 Å 
   (based on the standard deviation obtained from the bond length analysis). 
   In this case, the program will select frames with bond lengths between 1.4 Å and 1.6 Å.
4. Enter the indices of the two atoms involved in the bond.
5. Select the XYZ trajectory file containing the frames to be analyzed.
 Click “Extract Frames” to identify and extract all frames whose bond length lies within the interval defined in Step 3.
7. The selected frames will be written to a new file in the same folder as the original trajectory file.
8. In addition, a .txt file will be created in the same directory. This file will 
   contain the averagebond lengths and the stand deviation values associated 
   with each selected frame, and it may be used for further analysis or reference.
9. The extracted frames can be visualized using molecular visualization software using the 3D Molecular Viewer 
   available in gqteaWin or other software such as VMD, PyMOL, etc. 
   This allows you to examine the structural characteristics of the selected frames and gain 
   insights into the molecular behavior at the bond lengths corresponding to the minimum Helmholtz free energy.
10. The frame which interatomic distance closest to the average value is also saved in a separate 
    file named "frame_closest_to_average.xyz".
"""

    help_mol_geom_comparator = """COMPARISON OF MOLECULAR GEOMETRIC PARAMETERS

This module compares the geometric parameters of the same molecule taken from two
simulations. The usual case is one run of the isolated molecule and one run of the
same molecule in a water box, from which the solvent has already been removed.

INPUT FILES

Both files must be combined parameter files written by one of these tools, and both
must be of the same type:

 - All bond distance analysis    (all_bond_analysis_combined.txt)
 - All bond angle analysis       (all_angle_analysis_combined.txt)
 - All dihedral angle analysis   (all_dihedral_analysis_combined.txt)

The type is taken from the file's own title line, and the columns are located by the
names on its "# row" header line, so the files are read exactly as they were written.

HOW THE PARAMETERS ARE MATCHED

Atoms are NOT matched by their raw index. In a solvated run the analysis is usually
restricted to the solute, so its atoms keep the indices they have in the full box:
the three oxygens of the reference molecule may be atoms 295, 296 and 297 there while
they are atoms 29, 30 and 31 in the isolated run. The tool reads the
"# solute_atom_indices" header and renumbers every atom back onto the molecule, so
that C1-O295 in the box is recognised as the same bond as C1-O29 isolated.

Before anything is compared, the two files are checked against each other:

 - they must hold the same parameter type;
 - they must describe molecules of the same size;
 - every atom must carry the same element in both files.

If any check fails the comparison is refused and the offending atom is named. A wrong
atom mapping would produce results that look perfectly reasonable but are meaningless,
so the tool stops instead of guessing.

Parameters are matched regardless of how the atoms are ordered inside a row: a bond is
undirected, an angle keeps its vertex but may have its arms swapped, and a dihedral
read backwards has the same signed value.

MINIMUM OCCURRENCE FRACTION

Leave this blank (or 0) to keep every parameter. The all-* tools list any pair that
came within the connection distance in at least one frame, so a long trajectory picks
up contacts that are not real bonds - typically H-H pairs sitting just under the
1.7 A cutoff in a fraction of a percent of the frames. Set the field to, for example,
0.05 to ignore parameters present in fewer than 5% of the frames. The filter is applied
to both files before matching, so a rare contact cannot appear as a parameter that one
simulation is missing.

OUTPUT

One text file with a metadata header (both source files, their labels, frame counts,
atom scopes, the atom renumbering that was applied, and the counts below) and three
labelled sections:

 - matched            one row per parameter found in both files, with each file's
                      average, standard deviation and occurrence, the difference
                      (file 2 minus file 1), and the row number it came from in each
                      source file;
 - only_in_file_1     parameters present in the first file only;
 - only_in_file_2     parameters present in the second file only.

Bond distances are in angstroms and angles in degrees. Dihedral differences are wrapped
into (-180, 180], so a shift from +179 to -179 degrees is reported as +2 degrees rather
than -358.

The labels typed for the two files become part of the column names, for example
average_isolated and average_solvated, so the output is readable on its own. Every
column is whitespace separated and every comment line starts with "#", so the sections
can be read back with numpy.

THE RESULTS BOX

After a successful run the box reports how many parameters were matched, how many were
unique to each file, how many rows the occurrence filter dropped, where the output was
written, and the ten parameters whose average changed most between the two simulations.

RELATIVE DIFFERENCES (PERCENTAGES)

Two independent switches each add a signed percentage column to every matched row,
both defined as file 2 minus file 1:

 - Symmetric percent difference   100 * (avg_2 - avg_1) / mean(avg_1, avg_2)
 - Percent error vs file 1        100 * (avg_2 - avg_1) / avg_1

Either, both, or neither switch may be on. With neither switch on the output file is
written exactly as it always was: no percent column and none of the metric lines below.

A percentage is undefined, and written as "nan", when its denominator is too close to
zero to mean anything: below 1e-6 A for a bond distance, or below 1.0 degree for a bond
angle or a dihedral. Without this guard a dihedral averaging a few tenths of a degree
would turn a tiny, unremarkable shift into an enormous and meaningless percentage. The
number of undefined rows in the file is recorded in the header as
"# percent_undefined_rows".

Dihedral differences are wrapped into (-180, 180] before either formula is applied, and
for a dihedral the symmetric percent difference does not divide by the arithmetic mean
of the two angles but by their circular mean: two nearly identical dihedrals of, say,
+179 and -179 degrees average arithmetically to 0 degrees, which would divide by
(almost) zero, while the circular mean correctly sits near +179/-179.

GLOBAL METRICS

Whenever a comparison is written, its header also carries the mean absolute error and
the root-mean-square deviation over the whole matched set, in the parameter's own unit
(angstroms or degrees), as "# mae_..." and "# rmsd_...". "# global_metric_category"
names the parameter kind and "# global_metric_n" the number of matched parameters the
two figures were computed over. If a percentage switch is on, the same pair of metrics
is added over that percentage's absolute values, skipping any undefined row, as
"# mae_percent_difference" / "# rmsd_percent_difference" and/or
"# mae_percent_error" / "# rmsd_percent_error".

THE COMPARISON FIGURE

With "Open the comparison figure after comparing" on, a grouped bar chart shows both
files' averages, side by side, for the parameters that shifted most between the two
simulations. Each bar carries a +/- 1 standard deviation error bar taken straight from
its source file. "Parameters to plot" (blank = 25) chooses how many of the largest
shifts are shown, ranked by the size of the shift.

If a percentage switch is on, that percentage is also drawn, as a line on a right-hand
axis, because it shares no scale with the absolute values on the left. With both
switches on, the line always draws the symmetric percent difference, and its legend
entry names it as such. The figure opens in the same interactive viewer (zoom, pan,
save) used by every other tool in this program, and no image file is left behind next
to the parameter files.
"""

    help_bond_analysis = f"""BOND LENGTH ANALYSIS MODULE

This python module calculates: 
 - bond lengths (angstroms); 
 - average bond length (angstroms); 
 - bond length distribution function;
 - free energy (kcal/mol) using the probability distribution function.
 - The free energy is calculated using the formula G = -R*T*ln(P(r)), where P(r) is
   the probability distribution function of the bond lengths, i.e., P(r) is calculated
   as the number of frames per bin divided by the total number of frames.
   R is the Boltzmann constant, and T is the simulation temperature in kelvin.
 - With the 'Jacobian r2 correction (PMF)' switch enabled, the potential of mean
   force W(r) = -R*T*ln(P(r)/r^2) is reported instead. The r^2 factor removes the
   4*pi*r^2 volume-element bias of sampling a separation in three dimensions.
   Both forms are defined only up to an additive constant.
 - The 'Smooth free energy' switch applies a small moving average to the
   probabilities before the logarithm, which tames noise at fine bin widths.
   It is off by default here; leave it off for the raw -R*T*ln(P) curve.

The analysis is based on the TRAJEC.xyz file from a cpmd run.

PERIODIC BOUNDARIES (optional)
Leave 'Cell Lengths a b c' blank for an isolated or already-wrapped system. When
filled, the bond vector uses the orthorhombic minimum-image convention, so a pair
split across a periodic boundary in an unwrapped trajectory still gives the correct
short distance. Minimum image is exact only up to half the smallest box length, so
the maximum r must not exceed min(a,b,c)/2.

Bond lengths at or beyond the maximum r are excluded from the histogram and from the
free energy; the tool reports how many frames that affected.

PURPOSE AND SIGNIFICANCE
The bond length analysis is used to study the behavior of atoms or molecules in 
a system over time. It provides information on the average bond length, bond length 
distribution function, and free energy, which are important parameters in understanding 
the behavior of the interatomic bonding.

STEPS TO FOLLOW:
1. Load the TRAJEC.xyz file from the cpmd run by pressing on browse button.
3. Fill in the entry boxes, namely:
   3.1 Select two atoms to calculate the bond length.
   3.2 Enter the simulation temperature in kelvin.
   3.3 Specify the number of bins for the bond length distribution function.
   3.4 Optionally enter the cell lengths a b c for periodic boundaries.
   3.5 Click the 'Analyze' button to carry out the atomic bond analysis for the
       two selected atoms

 References:
 - J Mol Model (2011) 17:2159–2168 DOI 10.1007/s00894-010-0939-6
 - Science 275, 817 (1997) DOI: 10.1126/science.275.5301.817
"""

    help_bond_angle = f"""
This python module calculates: 
 - atomic bond angles (degrees); 
 - average bond angle (degree); 
 - bond angle distribution function;
 - bond angle free energy (kcal/mol) using the probability 
   distribution function.
    
STEPS TO FOLLOW:
1. Load the TRAJEC.xyz file from the cpmd run by pressing open 
   file button.
2. Choose the destination folder for your gqteaWin analysis files 
   by clicking the 
   'Save Dir' button.
3. Fill in all the entry boxes on the control panel.
4. Click the 'Exec' button to carry out the atomic bond analysis 
   for the two selected atoms.

The bond angle free energy is calculated using the formula
G = -R*T*ln(P(theta)), where P(theta) is the probability distribution
function of the bond angles, calculated as the number of frames per bin
divided by the total number of frames. R is the Boltzmann constant, and
T is the simulation temperature in kelvin.

With the 'Use sin(theta) Jacobian' switch enabled, the potential of mean
force W(theta) = -R*T*ln(P(theta)/sin(theta)) is reported instead. The
sin(theta) factor removes the volume-element bias of sampling an angle in
three dimensions. Both forms are defined only up to an additive constant.

The 'Smooth free energy' switch applies a small moving average to the
probabilities before the logarithm, which tames noise at fine bin widths.
Turn it off to see the raw -R*T*ln(P) curve.

PERIODIC BOUNDARIES (optional)
Leave 'Cell Lengths a b c' blank for an isolated or already-wrapped system.
When filled, both arms of the angle use the orthorhombic minimum-image
convention, so a triplet split across a periodic boundary in an unwrapped
trajectory still gives the correct geometry. Minimum image is exact only for
arms shorter than half the smallest box length; the tool warns if an arm
exceeds that.

Angles at or beyond the maximum angle are excluded from the histogram and the
free energy (they are not clamped into the last bin); the tool reports how
many frames that affected.

 References:

 - J Mol Model (2011) 17:2159–2168 DOI 10.1007/s00894-010-0939-6
 - Science 275, 817 (1997) DOI: 10.1126/science.275.5301.817
 """
    help_RDF = f"""
This python module calculates the radial pair distribution function 
(RDF) for the two selected atoms.
    
STEPS TO FOLLOW:
1. Load the TRAJEC.xyz file from the cpmd run by pressing open file 
   button.
2. Choose the destination folder for your gqteaWin analysis files by 
   clicking the 'Save Dir' button.
3. Fill in all the entry boxes on the control panel.
4. Click the 'Exec' button to carry out the atomic bond analysis for 
   the two selected atoms.

The radial pair distribution function (or simply radial distribution 
function - RDF) is a mathematical function that describes the probability 
density of finding a particle at a certain distance from another particle 
in a given system. It is commonly used in materials science, chemistry, 
and physics to analyze the spatial arrangement 
of particles in a system. The radial distribution function is defined as:

                 g(r) = 1 / (4πr²ρ) ∑ᵢ≠ⱼ δ(r - rᵢⱼ)

where r is the distance between two particles, ρ is the number density of 
particles in the system, and δ is the Dirac delta function. The sum is taken 
over all pairs of particles in the system, excluding pairs that include the 
same particle twice.The radial distribution function is often plotted as a 
function of r, and it provides information about the distribution of particles 
around a reference particle. If g(r) is close to unity, the particles are 
distributed randomly. If g(r) is greater than unity, the particles are more 
likely to be found at that distance from the reference particle. If g(r) is 
less than unity, the particles are less likely to be found at that distance. 
The radial distribution function is a powerful tool for characterizing the 
structural properties of a system, and it can provide insights into the nature 
of interactions between particles in the system.

 References:
Fischer-Colbrie, Bienenstock, Fuoss, Marcus. Phys. Rev. B (1988) 38, 12388
Jensen, K. M., Billinge, S. J. (2015). IUCrJ, 2(5), 481-489.
https://chem.libretexts.org/Bookshelves/Biological_Chemistry/Concepts_in_Biophysical_Chemistry_(Tokmakoff)/01%3A_Water_and_Aqueous_Solutions/01%3A_Fluids/1.02%3A_Radial_Distribution_Function#:~:text=g()%3D%CF%81(2,the%20radial%20pair%2Ddistribution%20function.

 """
    help_dihedral_angle = f"""
This python module calculates: 
 - dihedral angles in degrees; 
 - average dihedral angle in degrees; 
 - dihedral angle distribution function;
 - dihedral angle free energy (kcal/mol) using the probability distribution 
   function.
    
STEPS TO FOLLOW:
1. Load the TRAJEC.xyz file from the cpmd run by pressing open file button.
2. Choose the destination folder for your gqteaWin analysis files by clicking the
   'Save Dir' button.
3. Fill in all the entry boxes on the control panel.
4. Click the 'Exec' button to carry out the atomic bond analysis for the two selected atoms.

ANGLE RANGE
'Wrap dihedral to [-180, 180]' selects the range the angles are reported in.
With it OFF the angles are mapped to [0, 360) and the histogram spans
[0, maximum angle]. With it ON the angles keep their sign and the histogram
spans [-180, 180], so negative angles are binned rather than discarded.

FREE ENERGY
G = -R*T*ln(P(phi)), where P(phi) is the fraction of frames in each bin.
Unlike a bond length (4*pi*r^2) or a bond angle (sin(theta)), a dihedral has a
uniform volume element, so there is no Jacobian factor to divide out and no
switch for one: -R*T*ln(P(phi)) is already the potential of mean force. It is
defined only up to an additive constant.

The 'Smooth free energy' switch applies a small moving average to the
probabilities before the logarithm; turn it off for the raw curve.

PERIODIC BOUNDARIES (optional)
Leave 'Cell Lengths a b c' blank for an isolated or already-wrapped system.
When filled, all three connecting vectors use the orthorhombic minimum-image
convention. Minimum image is exact only for bonds shorter than half the
smallest box length; the tool warns if one exceeds that.

The computation of the dihedral angles in degrees was carried out using the the following algorithm:
    a = np.array(coords1)
    b = np.array(coords2)
    c = np.array(coords3)
    d = np.array(coords4)

    ab = b - a
    bc = c - b
    cd = d - c

    normal1 = np.cross(ab, bc)
    normal2 = np.cross(bc, cd)

    x = np.dot(normal1, normal2)
    y = np.dot(np.cross(normal1, bc/np.linalg.norm(bc)), normal2)

    angle_rad = np.arctan2(y, x)
    angle_deg = np.degrees(angle_rad)

The dihedral angle free energy is calculated using the formula G = -R*T*ln(P(r)), where P(r) is 
the probability distribution function of the dihedral angles P(r). The P(r) is calculated 
as the number of frames per bin divided by the total number of frames. 
R is the Boltzmann constant, and T is the simulation temperature in kelvin.

 References:
 - https://en.wikipedia.org/wiki/Atan2
 - https://en.wikipedia.org/wiki/Dihedral_angle 
 - J Mol Model (2011) 17:2159–2168 DOI 10.1007/s00894-010-0939-6
 - Science 275, 817 (1997) DOI: 10.1126/science.275.5301.817
 """

    help_selectFrames = f"""
To select frames from a TRAJEC.xyz trajectory and generate a Gaussian input file,
follow these steps:

1. Make sure the TRAJEC.xyz file from the CPMD run is in the same folder as gqteaWin,
   or specify the full path to the file in the entry box.
2. Choose the destination folder for your gqteaWin analysis files by clicking the 
   'Save Dir' button.
3. Fill in all the entry boxes on the control panel.
4. To create a new trajectory with selected frames only, fill in the first three entries 
   on the left-hand side: start frame, number of frames to skip between two selected 
   frames (second entry), and final frame (third entry).
5. To generate the Gaussian input file, fill in the remaining entry boxes.
6. Select the check box.
7. Click the 'Load File' button to load the TRAJEC.xyz file.
8. Click the 'Exec' button.

A new trajectory, named newTRAJEC.xyz, will be created from the selected frames. 
The Gaussian input file will have the generic name g16_input_x.gjf.
"""    
    
    help_spectraSH = f"""

This tutorial explains how to use this Python module to extract frames from a CPMD run 
and prepare input files for spectra and surface hopping molecular dynamics simulations
using GEOMETRY.xyz and TRAJECTORY from cpmd program. 

STEPS TO FOLLOW:

1. Specify the full path to the GEOMETRY.xyz and TRAJECTORY files from the CPMD run
   by pressing the respectively buttons on the right side of the screen.
2. Fill in all the entry boxes in the control panel.
3. To create the input files for spectra and SH dynamics, fill in the six entries boxes
   on the control panel: start frame, number of frames to skip between two selected 
   frames (second entry), final frame (third entry), number of states, initial state for
   TDDFT dynamics, charge on the system, cell parameters, cutoff energy, and dual. 
   The place-holder in the entries are self explained. 
7. Click the 'Exec' button to generate the input files.
8. Submit the prefix-SPECTRA-xxx.inp file created by gqteaWin to be running on cpmd program:
   8.1 -> mpirun -np 20 cpmd.x prefix-SPECTRA-xxx.inp > prefix-SPECTRA-xxx.out &
   8.2 -> After the calculation has finished, replace the GEOMETRY file by the one created
          by gqteaWin (prefix-GEOMETRY-xxx). Do not forget to change its name: 
          prefix-GEOMETRY-xxx --> GEOMETRY
    8.3 -> Restart the cpmd calculation with with prefix-SHTDDFT-XXX.inp input.

Notes: This kind of calculation does not work with Car-Parrinello molecular dynamics
       or Vanderbilt ultrasoft pseudopotentials. As a result, all the calculation 
       carried out here is done using BOMD and Martin-Truller pseudopotentials.

The inputs are used by the CPMD program to simulate the behavior of molecules 
as they undergo "surface hopping" between different energy states using a version of the 
Tully's trajectory surface hopping algorithm that has been adapted to use time-dependent 
density functional theory (TDDFT) to calculate the forces on the excited state surfaces.
The simulation works by starting with an initial configuration of the molecule and then 
computing the forces on the different excited state surfaces using TDDFT. The program then 
selects which surface to use as the "running surface" based on the current energy and other
factors. If a surface hop occurs, the running surface changes and the simulation continues 
on the new surface.
To perform this simulation, you need to declare a sufficiently large number of excited 
states using the "STATES" keyword in the TDDFT section. You also need to specify the 
initial running surface using the "FORCE STATE" keyword. After the simulation, a series 
of output files are generated that contain information on the state amplitudes, coupling 
strength, and transition probabilities between different states. These files are needed to 
restart the simulation from a previous point.
To gather statistics, you need to run the simulation multiple times using different initial
coordinates and velocities.

References:
1. E. Tapavicza, I. Tavernelli, and U. Rothlisberger, Phys. Rev. Lett. 98, 023001 (2007).
2. I. Tavernelli, E. Tapavicza, and U. Rothlisberger, J. Mol. Struct. : THEOCHEM 914, 22 (2009).

"""

    help_HB = f"""
Hydrogen bonds analysis tutorial

The geometrical parameters that characterize a hydrogen bond are bond length and bond 
angle.

1. Bond Length: Hydrogen bond length refers to the distance between the hydrogen atom 
and the atom it is bonded to. This length is generally longer than a typical covalent 
bond but shorter than van der Waals interactions. The exact length can vary depending 
on the atoms involved and the surrounding environment, but it typically falls in the 
range of 1.5 to 2.2 Angstroms.

2. Bond Angle: The bond angle in a hydrogen bond is the angle between the donor atom, 
the hydrogen atom, and the acceptor atom. In an ideal hydrogen bond, this would be a 
straight line, i.e., 180 degrees, but in reality, there can be some deviation from this. 
The closer the hydrogen bond angle is to 180 degrees, the stronger the bond tends to be, 
because this arrangement allows for optimal overlap between the involved orbitals.

It's important to note that these parameters are not fixed; they can be influenced by 
many factors, including the specific atoms involved in the bond, the surrounding chemical 
environment, temperature, pressure, and so forth. Understanding these parameters can give 
us insight into the strength and properties of the hydrogen bond and how it might behave 
under different conditions.

STEPS TO FOLLOW:

1. Specify the full path to the GEOMETRY.xyz and TRAJECTORY files from the CPMD run
   by pressing the respectively buttons on the right side of the screen.
2. Fill in all the entry boxes in the control panel.
    2.1 Specify the bond bin width and angle bin width
    2.2 Specify the simulation time step in atomic units
    2.3 Specify the amount of frames sipet between two frames collected
    2.4 Chose a directory to save the calculation results by pressing the 'Save dir' buttom
    2.5 Specify the temperature that MD was run
    2.6 Specify the maximum length between H--A, that is, the max r to be considered a 
        hydrogen bond.
    2.7 Specify atom labels involved in the hydrogen bond, such as donnor, H, and Acceptor

8. Press 'Exec' button to carried out the hydrogen bond analysis

"""
    help_mrt = """
MRT - MEAN RESIDENCE TIME (CLASSICAL)

The mean residence time is the average time an atom spends inside a
region, here a sphere of chosen radius around a central atom, before
it leaves. It describes how stable a coordination shell is and how
quickly its members exchange with the bulk.

STEPS TO FOLLOW TO CALCULATE MRT

1. Press 'Browse' and select the TRAJEC.xyz file from a CPMD run.
   The number of frames is counted on loading (the spinner turns
   while it does). All output files are written to the folder that
   contains the trajectory.

2. Fill in every field (only the tolerance may be left blank):
    2.1 Cutoff radius (Å): radius of the shell. An atom is inside
        when its distance to the shell center is <= this value.
        A good choice is the first minimum of the g(r) given by the
        Radial Distribution tool.
    2.2 Atom label for the shell center: 1-based index of the
        central atom (between 1 and the number of atoms).
    2.3 Atom symbol for MRT: element symbol of the atoms whose
        residence is measured (e.g. O). It must match the symbol
        written in the trajectory. The central atom is never
        counted, even if it has the same symbol.
    2.4 Atom label list to exclude: 1-based labels of atoms to leave
        out of the analysis, separated by whitespace, not commas
        (e.g. 12 15 40). Enter 0 to exclude nothing.
    2.5 Simulation time step: the MD time step, with its unit
        chosen beside it - a.u. (the default, as in the CPMD input;
        1 a.u. = 0.02418884 fs) or fs.
    2.6 Sampling interval (steps): number of MD steps between two
        frames saved in TRAJEC.xyz. The time between sampled frames
        is
            dt (fs) = time step (fs) x sampling interval.
    2.7 Tolerance: the largest number of consecutive sampled frames
        an atom may spend outside the shell without that excursion
        being counted as an exit. Choose its unit beside the field:
          frames - a whole number of sampled frames;
          fs     - a time, converted to frames as
                     frames = tolerance (fs) / dt (fs)
                   and ROUNDED DOWN: an excursion of n frames lasts
                   n x dt and is tolerated when n x dt <= the time
                   given, so a time between two multiples of dt acts
                   as the lower one (2.5 x dt -> 2 frames). n frames
                   and n x dt fs therefore give identical results.
        The default is 0 (blank means 0): every exit from the shell
        is counted. A gap of up to the tolerance between two in-shell
        frames is filled in (treated as inside); gaps at the start or
        end of the trajectory are not. The tolerance actually applied
        is shown in frames and fs when the run starts.

3. Press 'MRT calculation'. The trajectory is read once, in the
   background: the spinner turns and the line beside it shows what
   is being done (reading frame n of N, applying the tolerance,
   writing files). The parameters and the per-atom results are shown
   in this box when it finishes. Every frame must list the atoms in
   the same order as the first one. Press 'Close' to close the
   window.

OUTPUT FILES (times in ps)

  mrt.dat          One row per frame: frame number, time, and one
                   column per atom of the chosen symbol that entered
                   the shell at least once (1 = inside, 0 = outside),
                   after the tolerance correction.
  mrt_total.dat    Time and the total number of atoms inside the
                   shell (the coordination number) in each frame.
  mrt_summary.dat  The total simulation time, the time between
                   frames and the tolerance (frames and fs), then for
                   each atom:
                     total rt  - total time spent inside the shell
                     exits     - number of exits: inside -> outside
                                 steps whose excursion lasts more
                                 than the tolerance (an excursion
                                 still under way at the end of the
                                 trajectory counts only if it is
                                 already longer than the tolerance)
                     mrt       - total rt / exits, or total rt when
                                 the atom was never seen to leave
                                 (then a lower bound)

A plot of the coordination number against time is opened in the
interactive plot viewer.

NOTES

- Distances are plain Cartesian distances: periodic boundary
  conditions are not applied.
- Up to version 0.9.5 mrt_summary.dat counted entries into the
  shell ('exchange') and mrt was total rt / entries; it now counts
  exits. The two differ by at most one per atom (an atom inside at
  the start, or outside at the end).
- The text in this box is replaced by the parameters and the
  results when a calculation runs; reopen the tool to see this
  help again.

MRT AND COORDINATION NUMBER

The coordination number is the number of atoms or molecules in
direct contact with a central atom. A higher coordination number
often means a more constrained environment and a longer residence
time, but the relationship depends on the system and on factors
such as temperature, pressure and the potential energy landscape,
so the two should be analysed together.
"""

    help_mrt_advanced = """
MEAN RESIDENCE TIME (MRT)

Measures how long an atom, or a group of atoms, stays inside a spherical
shell of a chosen radius around a reference point, across the frames of an
.xyz trajectory.

WHAT TO ENTER

Setup tab
  Delta t between saved frames   The time between the frames actually
                                 written to the file, not the MD time step.
  Cutoff radius (A)              The shell radius. Take it from the first
                                 minimum of the corresponding g(r), which the
                                 Radial Distribution tool will give you.
  Tolerance frames (t*)          Bridges short excursions: a particle that
                                 leaves for no more than t* frames and comes
                                 back is treated as never having left.
  Cell lengths a b c (A)         Optional. Leave blank for no periodic
                                 boundary. When given, distances use the
                                 minimum-image convention and the cutoff must
                                 not exceed half the shortest edge.
  Scan t* values                 Optional list, e.g. 0 1 2 5 10. The summary
                                 then shows one row per value.
  Output folder                  Optional. Blank writes next to the .xyz file.

Setup tab, Advanced
  Integration rule               How R(t) becomes a time constant. Truncate at
                                 first zero crossing is the default. Use the
                                 exponential fit when R(t) has not decayed to
                                 zero inside the lag range; the summary tells
                                 you when that happened, by reporting that all
                                 available lags were used.
  Maximum lag (frames)           Blank uses a tenth of the trajectory. Raise it
                                 if the correlation is still decaying at the
                                 end of the range.
  Censor boundary events         On by default. Turn it off only to reproduce a
                                 number from an older version.

Definitions tab
  Reference mode / definition    What the shell is centred on: one atom, or
                                 the geometric centre or centre of mass of a
                                 group of atoms.
  Observed mode / definition     What is being watched: one atom, every atom
                                 in a list tracked separately, or groups
                                 followed by their centre.
  The inline hint under each box shows the exact syntax and an example for
  the mode you have selected. All atom indices are 1-based.

  Atom indices accept RANGES as well as single values. A range is written
  low-high and is inclusive, so

      3-7,10,15-17

  means exactly the same as

      3,4,5,6,7,10,15,16,17

  Ranges and single indices can be mixed in any order, separated by commas
  or spaces, and they work inside group definitions too (1-3; 4-6). The
  order you type is preserved. Ranges must ascend and start at 1: entries
  like 7-3, 0-5, 3- or 3-5-7 are rejected with an explanatory message.

WHAT THE RESULTS MEAN

  Mean residence time <T>
      The average duration of one complete residence event, with a
      block-averaged uncertainty. Events that were already running when the
      trajectory started, or had not ended when it stopped, are excluded
      (censored) and counted separately: including them at their truncated
      length biases <T> downwards, and does so worst for the longest-lived
      species. If the censored count is a large fraction of your events, the
      trajectory is probably too short for the process you are measuring.

  IMM survival integral
      The integral of the survival function averaged over time origins, in
      the sense of Impey, Madden and McDonald, J. Phys. Chem. 87 (1983) 5071.
      Mathematically this is the mean residual time <T^2>/(2<T>). It equals
      <T> only for exponential kinetics and is larger when the duration
      distribution is broad, which is the usual case. The two numbers are
      reported separately because they answer different questions; quoting
      one as if it were the other is a common mistake.

  Intermittent time from R(t)
      From the rescaled correlation R(t) = (C(t) - <h>)/(1 - <h>), which
      ignores whether the particle left and came back. It is integrated only
      over a bounded lag range (a tenth of the trajectory by default,
      truncated at the first zero crossing) because the longest lags average
      over very few time origins and are noise. The summary states which rule
      was used and how many lags it covered.

A WARNING ABOUT t*

The result depends strongly on the tolerance time. Laage and Hynes,
J. Phys. Chem. B 112 (2008) 7697, showed that the conventional t* = 2 ps can
seriously overestimate residence times for low-barrier exchange. Use the
scan field and report the sensitivity rather than a single number.

OUTPUT FILES

  <name>_continuous_survival.dat        time, S(t)
  <name>_intermittent_correlation.dat   time, C(t), R(t)
  <name>_mrt_event_durations.dat        one row per residence event
  <name>_mrt_summary.txt                the full summary shown on the
                                        Results tab

'Show plots' opens S(t), C(t)/R(t) and the event-duration distribution in the
interactive viewer. No image files are left next to your data.
"""

    help_vaf = f"""
TUTORIAL

VAF - Velocity Autocorrelation Function 

Velocity autocorrelation function (VAF), also known as 
the velocity autocorrelation coefficient, is a measure 
used in statistical mechanics and physics to quantify 
the correlation between the velocity of a particle at 
one time and its velocity at a later time. 
Mathematically, for a system of particles, the VAF 
for a single particle "i" can be expressed as:

C(t) = <v_i(0),v_i(t)>

Here, < > denotes the ensemble average, v_i(0) is the 
velocity of the particle "i" at time "0", and v_i(t) 
is the velocity at some later time "t". VAF represents 
the memory of the system or how much the system 
"remembers" its past states. A rapid decay of VAF means 
the system has little memory of past velocity states, 
while a slower decay indicates a longer memory.

Importance of VAF:

1. Understanding System Dynamics: The VAF gives us 
    insight into the dynamics of the system. By examining 
    how the VAF decays with time, we can get an idea of 
    how the velocity of a particle changes over time and 
    the nature of the interactions within the system.

2. Determining Diffusion Coefficients: In many-body 
    systems, the VAF is directly related to the 
    self-diffusion coefficient through the Green-Kubo 
    relations. The integral of the VAF over all time 
    gives the diffusion coefficient, which is a crucial 
    quantity in understanding transport phenomena.

3. Testing Molecular Dynamics Simulations: In molecular 
    dynamics simulations, the VAF is an important test for 
    the correctness of the simulations. The VAF can be 
    compared between experimental data and simulations to 
    assess the quality of the models and force fields used.

4. Spectral Properties: The Fourier transform of the 
    VAF gives the power spectral density of the velocity, 
    which can provide important information about the 
    frequency components of a particle's motion and the 
    underlying dynamical processes.

5. Study of Liquids and Gases: VAF is also crucial 
    in the study of the dynamics of liquids and gases, 
    particularly in understanding viscosity and thermal 
    conductivity. The Green-Kubo relations also link the 
    autocorrelation functions of the stress tensor in a fluid 
    to its shear viscosity and thermal conductivity.

STEPS TO FOLLOW TO CALCULATE MRT

1. Specify the full path to the TRAJECTORY files from 
    a CPMD run by pressing the 'Open' button on  
    the right side on the control panel.

2. Fill in all the entry boxes in the control panel.
    2.1 Specify the start frame
    2.2 Specify the amount of frames to use in the VAF 
        calculation.

3. Press 'Exec' button to carried out the MRT

"""
    help_solBox = f"""A solvation box, often used in molecular dynamics simulations, is a box that contains a solute (like a protein) and a solvent (like water). The purpose of the solvation box is to mimic a realistic biological environment for the solute.

There are two main things that a solvation box can do¹²:
1. Generate a box of solvent. This is done when you have a structure file with a box, but without atoms.
2. Solvate a solute configuration, like a protein, in a bath of solvent molecules. This is done when you have a solute and a solvent.

The box of solute is built by stacking the coordinates read from the coordinate file. These coordinates should be equilibrated in periodic boundary conditions to ensure a good alignment of molecules on the stacking interfaces¹².

Solvent molecules are removed from the box where the distance between any atom of the solute molecule and any atom of the solvent molecule is less than the sum of the scaled van der Waals radii of both atoms¹².

In some cases, a layer of water of a specified thickness can be placed around the solute¹². This is often done to simulate the hydration shell that surrounds proteins in a biological environment.

It's important to note that the usefulness of the van der Waals radii depends on the atom names, and thus varies widely with the force field¹²..

Source: Conversation with Bing, 19/12/2023
(1) gmx solvate — GROMACS 2018 documentation. https://manual.gromacs.org/documentation/2018/onlinehelp/gmx-solvate.html.
(2) gmx solvate - GROMACS 2023.3 documentation. https://manual.gromacs.org/current/onlinehelp/gmx-solvate.html.
(3) Solvating the Protein - University of Illinois Urbana-Champaign. https://www.ks.uiuc.edu/Training/Tutorials/namd/namd-tutorial-html/node7.html.
(4) en.wikipedia.org. https://en.wikipedia.org/wiki/Solvation.
"""
    mixture_solvent_box = f""" Mixture Solvent Box Builder: A Step-by-Step Guide
The Solvent Box Builder allows you to generate a solvent box with a mixture of two different solvents. 
This feature enables the simulation of complex environments where multiple solvent types coexist, such 
as aqueous-organic mixtures or binary solvent systems. Users can specify the composition of each solvent,
ensuring the correct ratio in the final solvent box. With this feature, you can:Select two different 
solvent molecules (Solvent A and Solvent B) in XYZ format. Specify the composition of the mixture 
(e.g., 40% Solvent A and 60% Solvent B). Define minimum distances between solvent molecules and the 
solute at the center. Ensure a specified minimum distance between solvent molecules to avoid overlap.
By combining two solvents in precise proportions, this feature expands the application's 
utility for more realistic molecular simulations.

Charge and spin: enter the solute charge and the charge of one solvent A and one solvent B molecule;
the net charge is computed once the inserted counts are known. The total spin multiplicity is required
and never guessed; it is checked after the build ('Update properties' re-checks it without rebuilding).
Pre-optimization (optional) pushes intermolecular contacts out to the target contact scale under
periodic boundaries, as rigid or flexible molecules, and wraps every molecule whole into the cell
(*_preopt.xyz). The Construction tab shows the build: solvent A blue, solvent B green, solute orange.
"""

    shared_wall_box = f""" Shared-Wall Double Solvent Box Builder: A Step-by-Step Guide
The Shared-Wall Double Solvent Box Builder creates two adjacent solvent regions stacked along
the z axis. Box 1 and Box 2 share one common face, but no wall atoms or boundary markers are
written to the final XYZ file. Each region can use its own pure solvent, binary solvent
mixture, or binary solvent mixture with one centered solute molecule. The two regions share
the same a and b lattice dimensions and use separate c heights. Periodic minimum-image clash
detection is applied using the full combined box.

Charge and spin: charges per box and species; one total spin multiplicity for the whole cell (required,
never guessed, checked after the build). Pre-optimization (optional) relaxes the combined cell while a
restraint keeps every molecule's centre of mass in the region it was packed into, so the interface is
preserved; without periodicity, soft walls act on the outer faces only, never at the interface. The
pre-optimized structure (*_preopt.xyz) is in cell coordinates; the packed file keeps its z shift.
"""
    
    single_solute_solvent_box = f""" Single Solute Solvent Box Builder: A Step-by-Step Guide
The Solvent Box Builder allows you to generate a solvent box with just one solute molecule simulating
the infinite dilution. This feature enables the simulation of complex environments where the solute
is solvated by the solvent molecules. The users can specify any kind of solvent and solute. The user
should define a minimum distances between solvent molecules and the solute and solvent distance, avoiding
overlap between the solute and solvent molecules.

Charge and spin: enter the solute charge and the charge of one solvent molecule; the net charge is
computed once the number of inserted solvent molecules is known. The total spin multiplicity (2S+1) is
required and is never guessed from the electron count; it is checked after the build (parity and
1 <= M <= N_e + 1), and 'Update properties' re-checks a corrected value without rebuilding.

Pre-optimization (optional): pushes the intermolecular contacts left by the random insertion out to
d >= target contact scale x (r_i + r_j) (default 0.90; it must exceed the packing vdW scale, which the
insertion already guarantees) under periodic boundary conditions. 'Rigid molecules' moves whole
molecules only; 'Flexible molecules' also lets bonds and angles relax around the input geometry.
Afterwards each molecule is wrapped whole into the cell, so no molecule is split across a face. The
pre-optimized box is written to *_preopt.xyz.

The Construction tab shows the box while it is built and pre-optimized (Turn/Tilt/Zoom buttons).
"""

    solvent_box = f""" Solvent Box Builder: A Step-by-Step Guide
The solvent Box Builder allows you to generate a solvent box with a single solvent. 
This feature enables the simulation of complex environments, such as aqueous or organic solvent systems. 
With this feature, you can select a solvent molecule in XYZ format. Define minimum distances between 
solvent molecules. Ensure a specified minimum distance between solvent molecules to avoid overlap.
"""

    help_plots = """
CPMD Energy File Plotting ApplicationWelcome to the CPMD Energy File Plotting 
Application. This application allows you to read CPMD energy files, extract 
energy data, and visualize it through various types of plots, such as fictitious
and ionic kinetic energy, temperature, Kohn-Sham energy, total energy, and CPU time.

 "CPMD ENERGY FILE PLOT".

1. User Interface Overview

The application is divided into several sections:Plot Selection: A series of switches 
where you can choose the type of plot to generate. File Selection: A section for 
selecting the CPMD energy file. Time Step and Unit Selection: Inputs for specifying 
the simulation time step and selecting the x-axis unit. Action Buttons: Buttons 
to execute the plot generation or to close the application

2. Steps to Generate Plots
Step 1: Select a CPMD Energy File

Click the "Browse" Button:
This opens a file dialog that allows you to locate and select the CPMD energy file 
on your computer. The file format should be .txt or similar, containing data 
with 8 columns.

View the Selected File:

Once the file is selected, the file path will be shown in the "Select cpmd 
ENERGY file" input box.Verify File Content: If the file is in a valid format, 
the number of steps will be displayed in the multi-line text area, along 
with a confirmation that the ENERGY file has a valid format.

Step 2: Set the Simulation Time Step
Enter the Time Step:

In the "Simulation Time Step" input box, enter the time step for your 
simulation. This value is used for plotting time-related data, like 
when the x-axis unit is in femtoseconds (fs) or picoseconds (ps).

Select the X-Axis Unit:

Choose the unit for the x-axis from the drop-down menu. Available options 
are: Steps: Plots the x-axis based on simulation steps.fs (Femtoseconds): 
Plots time in femtoseconds, based on the simulation time step.
ps (Picoseconds): Plots time in picoseconds.

Step 3: Choose the Plot Type

Select the Type of Plot:

Turn on the switch for the plot type you want to generate. The following options 
are available: Fictitious and Ionic Kinetic Energy Plot: Plots fictitious 
and ionic kinetic energies from the CPMD simulation.Temperature Plot: 
Plots the simulation temperature in Kelvin. Kohn-Sham Energy Plot: 
Plots the Kohn-Sham potential energy in Hartrees (Ha).Kohn-Sham and Ionic 
Kinetic Energy Plot: Plots both Kohn-Sham and ionic kinetic energies.
Total Energy Plot: Plots the total energy (fictitious, Kohn-Sham, and 
ionic kinetic energies). CPU Time Plot: Plots CPU time spent per simulation step.
You Can Select Multiple Plots:

You can choose one or more plot types by enabling the respective switches. 
The application will generate plots for all the enabled options.

Step 4: Plot the Data
Click the "Plot" Button:

Once the file is selected, time step is set, and plot types are chosen, 
click the "Plot" button. The application will process the data and 
generate the requested plots.

View the Plot:

A new window will open displaying the plot. You can resize or close 
the window as needed.
Step 5: Close the Application
Click the "Close" Button:
To exit the application, simply click the "Close" button.
4. Plot Types Explained
Here is a description of the various plot types you can generate:

Fictitious and Ionic Kinetic Energy:

Displays the fictitious energy of the simulation (energy in fictitious 
particles), and the difference between ionic kinetic energy and 
the total energy.

Temperature Plot:

Displays the temperature of the simulation in Kelvin, which is derived 
from the kinetic energy of the particles.
Kohn-Sham Energy: Shows the Kohn-Sham potential energy, an essential 
quantity in Density Functional Theory (DFT) used to describe the 
electron interactions.
Kohn-Sham and Ionic Kinetic Energy:

Displays both the Kohn-Sham energy and the ionic kinetic energy in one 
plot, giving insight into how these energies 
evolve during the simulation.
Total Energy:

Combines fictitious, Kohn-Sham, and ionic kinetic energies into a single 
plot, providing an overview of the total energy during the simulation.

CPU Time:

Displays the time spent by the CPU per simulation step, helping to evaluate 
computational performance over time.

5. Handling Errors

File Format Issues:

If the selected file does not conform to the expected format (8 columns), 
an error will be displayed in the message area. Ensure that the file has 
valid data before attempting to plot.

Time Step Errors:

If the simulation time step is missing or invalid, an error message will 
appear. Double-check your input to ensure it’s a valid numerical value.

No Data Errors:

If no data is available or if the data is not loaded correctly, the 
application will display an error, prompting you to check your file 
and settings.

6. Example Workflow

Select File: Click "Browse" to select your energy.txt file.Set Time Step: 
Enter the time step, e.g., 0.5. Select X-Axis Unit: Choose "fs" for 
femtoseconds.

Select Plot Types: Turn on "Fictitious and Ionic

Kinetic Energy" and "Temperature Plot."

Generate Plot: Click "Plot." Two plot windows will open, each displaying 
the selected plot.

7. Additional Features

Help Section:

In the text area at the bottom, some help information from the HelpGqteaWin 
class is displayed. This can guide you through specific functions or 
additional tips related to CPMD energy analysis.

8. Troubleshooting

Plot Doesn’t Appear: Ensure that the energy file is in the correct format a
nd that you've entered a valid time step and selected a plot type.CPU Time 
Appears Unusual: The CPU time plot reflects the time taken per step and 
can vary based on the complexity of the simulation and hardware capabilities. 
By following this manual, you should be able to use the CPMD Energy File 
Plotting Application to visualize data from CPMD energy files and gain
valuable insights into the energy dynamics of your molecular simulations.

"""

    Json_Plot_Options = """
JSON PLOT FILE

Re-opens figures that a gQTEA analysis tool has already produced, plotting
them straight from the JSON file without recomputing anything.

Every analysis tool that shows interactive figures writes this file next to
your data. Pick one with Browse, check the figure list that appears here,
then press Plot.

Because the file already describes the figures completely, all the other
options in this panel (the CPMD plot switches, the time step, the x-axis
unit and the gqteaMD column selectors) are disabled while this plot type is
selected.

EXPECTED FORMAT

A JSON array of figures. Each figure is either a single curve

    {"x": [...], "y": [...], "xlabel": "...", "ylabel": "...",
     "title": "...", "xlim": [lo, hi], "ylim": [lo, hi]}

or several labelled curves drawn together

    {"series": [{"x": [...], "y": [...], "label": "..."}, ...],
     "xlabel": "...", "ylabel": "...", "title": "..."}

xlabel, ylabel, title, xlim and ylim are optional. Inside one curve, 'x' and
'y' must be lists of finite numbers of equal length.

If the file cannot be used, the message names the figure at fault - for
example "Figure 3: 'x' and 'y' must have the same length (5 vs 4)." - so you
can find the problem without opening the file.
"""

    Table_Plot_Options = """
MULTI-COLUMN DATA FILE

Plots any numeric table with any number of columns:

    column 1          -> x axis
    columns 2, 3, ... -> one y-axis curve each, all against the same x

Pick a file with Browse, check the column list that appears here, then
press Plot. All other options in this panel are disabled for this type.

ACCEPTED LAYOUT

    # comment lines are ignored (also lines starting with ! % @ //)
    time  E_kin  E_pot  E_tot          <- optional column-name header
    0.0   1.20   -15.3  -14.1
    0.5   1.25   -15.4  -14.15   # trailing comments are ignored too

- Columns may be separated by spaces, tabs or commas (CSV).
- Blank lines and comment lines are skipped wherever they appear.
- If a column-name header is present, the y-column names are used as the
  legend labels and the first name as the x-axis label. Without one, the
  curves are labelled "Column 2", "Column 3", ...
- The header is the last text line before the first row of numbers. It is
  never read as data, and its number of names must match the number of
  columns. Column names in a commented line (e.g. "# x y1 y2") are ignored
  like any other comment.
- After the data starts, every line must contain the same number of
  finite numbers; otherwise the message names the line at fault.

CUSTOMISING THE FIGURE

- Table x-axis label / Table y-axis label: type your own axis titles.
  Left blank, the x axis uses the first column's name (or "Column 1") and
  the y axis reads "Value".
- Y columns to plot and their line styles: after a file is loaded, one
  row per y column appears. Its switch chooses whether that column is
  plotted (all are on by default; at least one must stay on), and its
  dropdown sets the curve's style: Solid, Dashed, Dotted, Dash-dot,
  Line + markers or Markers only (default: Solid).
- These settings are reset when another file is loaded or the plot type
  is changed.
"""

    Bar_Plot_Options = """
BAR CHART DATA FILE

Draws a table with any number of columns as a bar chart:

    column 1          -> x axis: one bar group per row. It may hold text
                         labels (atom symbols such as C1, O7, H8) or
                         numbers; either way they are shown as written.
    columns 2, 3, ... -> one bar series each (numbers only)

Pick a file with Browse, check the column list that appears here, choose
the columns to plot, then press Plot. With several columns selected, the
bars of each row are drawn side by side and a legend names each series.
All other options in this panel are disabled for this type.

ACCEPTED LAYOUT

    CONDENSED INDICES (Hirshfeld)          <- title line, ignored
    atom    q(N)     f-       f+           <- optional column-name header
    C1     -0.0390   0.0658   0.1285
    O7     -0.1978   0.1460   0.0465   # trailing comments are ignored

- Columns may be separated by spaces, tabs or commas (CSV).
- Blank lines and comment lines (starting with # ! % @ //) are skipped.
- The header is the last text line before the first data row; its names
  label the series in the legend and the first name labels the x axis.
  Without one, the series are called "Column 2", "Column 3", ...
- A data row is a label (or number) followed by numbers. Once the data
  starts, every row must have the same number of columns and finite
  numbers in columns 2 onward; otherwise the message names the line.
- A title line before the header must contain some text after its first
  word (e.g. "Step 5" alone would be read as a data row): comment it out
  with # if in doubt.

CUSTOMISING THE FIGURE

- Table x-axis label / Table y-axis label: type your own axis titles.
  Left blank, the x axis uses the first column's name (or "Column 1") and
  the y axis reads "Value".
- Columns to plot as bar series: after a file is loaded, one switch per
  data column appears (all on by default; at least one must stay on).
  Series keep the file's column order in the legend.
- These settings are reset when another file is loaded or the plot type
  is changed.
"""

    Plotting_Options = """
Choose from multiple plot types, including:
    - Fictitious and Ionic Kinetic Energy
    - Temperature
    - Potential Kohn-Sham Energy
    - Kohn-Sham Plus Ionic Kinetic Energy
    - Total Energy
    - CPU Time by Step
    - Flexible X-Axis Units: Select the unit for the x-axis from steps, 
      femtoseconds (fs), or picoseconds (ps).
Interactive GUI: User-friendly interface with options to browse files, select plots, and view results.
For more information on each plot type and how to use the application, 
refer to the Help section in the application manual.

"""

    sh_geom_analyzer = """
   This program is designed to process surface hopping (SH) simulation data by separating 
trajectory frames according to electronic states. It features a graphical user interface built 
with Python and the Toga framework. When you open the program, you will be prompted to input 
the total number of states present in your simulation. This number should reflect all possible 
electronic states, typically starting from zero.
    After entering the number of states, you should click on the "Browse" button to select the 
root directory that contains all the simulation subfolders. Each subfolder must include two 
essential files: SH_STATE.dat, which contains the time evolution of electronic states, and 
TRAJEC.xyz, which contains the atomic trajectories for each frame. The program scans all 
subfolders inside the selected root directory.
    Once the directory is selected and the number of states is entered, you can proceed by 
clicking the "Extract Frames" button. The program will start reading each SH_STATE.dat file to 
determine the state associated with each frame. Simultaneously, it will read the TRAJEC.xyz file 
to extract the atomic configurations for each frame. For each frame, the program checks the 
associated state and writes that frame into a separate file named stateX.xyz, where X is the 
state number. These files are generated within each subfolder and also consolidated in the root 
folder.
    At the end of the process, the program calculates the average occupation of each electronic 
state across all simulations. It generates an output file called sh_avg_perc.dat, which 
summarizes how frequently each state appears as a percentage. This file is saved in the root 
directory. The content of sh_avg_perc.dat lists each state number, the average count of 
frames in that state, and the corresponding percentage.
   If a required file is missing in a subfolder, the program will display a warning message in 
the output window and skip that subfolder. The user is notified in case the SH_STATE.dat or 
TRAJEC.xyz file is not found. The text window in the interface displays all the progress logs, 
including which directories are being processed, whether files are missing, and whether the 
process was successful. Once the processing is complete, the user can simply close the 
application by clicking the Close button.
    The program creates stateX.xyz files inside each subfolder because it processes each 
trajectory file individually. As it reads the TRAJEC.xyz file from a subfolder, it immediately 
classifies each frame based on its associated electronic state and writes the frames into 
separate files named according to the state, such as state0.xyz, state1.xyz, and so on. 
These output files are saved directly in the same subfolder where the input files are located.
    This approach is useful because it allows the user to check how each individual simulation 
contributes to the distribution of frames across the electronic states. It makes it easier 
to verify and debug the results of each specific simulation run before looking at the 
combined data.
    However, this step is not strictly necessary if the user is only interested in the overall 
combined trajectories separated by states. The program already performs a second step where it 
consolidates all the stateX.xyz files from every subfolder into a single file for each state 
in the root directory. These consolidated files contain the full trajectory information grouped 
by state across all subfolders.
"""

    help_molecular_design = """
MOLECULAR DESIGN

Draw a molecule with the mouse - or import one from a structure file - pre-
optimize its geometry, and send the result to the 3D viewer, or save it as an
XYZ, Gaussian input, MOL, SDF, MOL2 or PDB file.

TWO WINDOWS

The Design tab is a launcher. It opens two windows that work together:

  . Periodic Table - click an element to select it.
  . Molecular Design Canvas - draw the molecule, and run the optimization.

Leave both open side by side. Choosing an element in the periodic-table window
takes effect in the canvas window immediately, and the selected element is
shown in both windows and on the Design tab. Either window can be closed and
reopened at any time without losing the drawing: the structure is held by the
tool itself, not by the windows. Closing the Molecular Viewer closes both.

DRAWING

  . Click an empty part of the canvas to place an atom of the selected element.
  . Press the left button on one atom, drag to a second atom and release to
    create a single bond between them.
  . Press on an atom, drag to empty space and release to grow a new atom of
    the selected element, already bonded to it. It is placed in the direction
    you dragged, at the typical single-bond length for the two elements, so
    the structure starts out close to its relaxed geometry.
  . Click a bond to step through the bond types:

        single -> double -> triple -> resonance -> single

    Clicking a bond that is already at the end of its cycle returns it to a
    single bond, so one gesture both raises and lowers the bond type. The types
    on offer depend on the two elements: a C-C bond reaches all four, a C-O
    bond skips triple, and an O-H bond stays single.
  . Right-click an atom or a bond, without dragging, to delete it. Deleting an
    atom also deletes every bond attached to it.
  . Undo steps back through the last 50 edits, including Clear.

Hydrogens are not added while you draw. Draw them, or press 'Add hydrogens'
(see ADDING HYDROGENS) once the heavy atoms and bond types are in place.

Clicking an atom (without dragging) picks it for a measurement - see
MEASURING.

BUILDING IN 3D

The canvas is three-dimensional. Every atom has a depth, and the view can be
turned and moved at any point while you build. The mouse works as in the 3D
viewer's window:

  . Drag an empty part of the canvas (or a bond) to rotate the molecule about
    its centre. A drag that starts on an atom still draws a bond.
  . Right-drag anywhere to pan (move the view). A right-click without
    dragging still deletes.
  . Turn the mouse wheel to zoom in and out about the pointer; 'Zoom +' and
    'Zoom -' zoom about the centre of the canvas. 'Reset view' returns to the
    original, unrotated view.

Atoms further away are drawn smaller and paler. Rotating, panning and zooming
only change how you look at the molecule: they are not edits, they are not on
the Undo list, and they do not discard an optimized geometry.

A clicked atom is placed on the screen-facing plane through the centre of the
molecule, and an atom grown from another is placed at the same depth as the
atom it grows from. To build out of the drawing plane - a tetrahedral carbon,
a substituent above a ring - rotate the view first, then grow the new atom
from the side you can now see. When atoms overlap on screen, a click picks
the one in front.

RESONANCE BONDS

A resonance bond is a delocalized bond: the aromatic bonds of benzene, the two
equivalent C-O bonds of a carboxylate, the C-N bond of an amide. It is drawn as
one solid line with a dashed line beside it, and it is treated as bond order
1.5 throughout, so it counts as one and a half bonds towards an atom's valence
and relaxes to a length between a single and a double bond. A benzene ring
drawn with six resonance bonds optimizes to six equal 1.40 A bonds in a flat
ring.

Delete or change a resonance bond exactly like any other: right-click to remove
it, or click it to continue round the cycle back to single.

PRE-OPTIMIZATION

'Pre-optimize geometry' relaxes the drawing into a realistic three-dimensional
structure. The drawn positions are the starting point; a drawing that is still
flat is first lifted slightly off its plane, while one you have already built
in 3D starts exactly as drawn. The geometry is relaxed with a
compact force field: harmonic bond stretching with lengths taken from the
covalent radii and adjusted for the bond type, angle bending at the VSEPR angle
for each atom (counting lone pairs, which is what makes water bend instead of
coming out linear), a twofold torsion term on double and resonance bonds to
keep them planar, and a repulsive term that stops distant parts of the molecule
from overlapping.

The structure is checked before the run. These stop it:

  . the canvas is empty;
  . an atom is left unbonded beside a molecule, which is almost always a stray
    click;
  . an element has no covalent radius in the program's tables.

These are only reported, and the run goes ahead:

  . an unusual valence, such as five bonds on a carbon;
  . an isolated resonance bond, one with no resonance bond at either end, since
    delocalization over a single bond has no meaning;
  . more than one disconnected fragment, which are optimized together.

A run that does not converge is reported with the minimizer's own message, and
the partially relaxed structure is still available to send on.

When the run finishes, the canvas is updated with the optimized geometry: the
molecule relaxes in place, without moving or turning. Rotate the view to
inspect it. This counts as one edit, so Undo brings your original drawing
back. Further edits build on the relaxed structure, and pre-optimizing again
starts from it. If you change the drawing while an optimization is running,
that result is discarded rather than overwriting your edit.

LIMITS

This is a pre-optimizer that produces a reasonable starting geometry for a real
CPMD, cp.x or ORCA calculation. It is not a calibrated force field: the
energies it reports are in relative units and mean nothing outside a single
run. It is tuned for main-group, mostly organic molecules, and geometries with
a steric number of six (octahedral) come out distorted.

SENDING THE RESULT TO THE 3D VIEWER

'Send to 3D viewer' transfers the optimized structure and opens the 3D viewer
window automatically, bringing it to the front if it is already open. The
connectivity you drew is transferred with it, so the bonds you made are the
bonds you see. The 3D view draws every bond the same way whatever its type:
bond order shows up in the geometry, where a resonance bond is visibly shorter
than a single one.

If the 3D window cannot be opened - a missing OpenGL driver, a blocked window -
a dialog reports the reason. The structure has still been transferred, so
'Display Molecule/Trajectory' and 'Save Current Frame XYZ' remain available.

Editing the drawing again discards the previous optimization, so the structure
you send is always the one you last optimized. Rotating or panning the view
does not.

IMPORTING A STRUCTURE

'Import structure...' (File row of the canvas window) replaces the drawing with
the structure in a file, ready to edit with every tool above. The import is
one edit: Undo brings the previous drawing back. The molecule is centred, the
view is reset, and it is zoomed out if needed to fit the canvas.

  Format                           Extensions          Bonds in the file
  XYZ                              .xyz                none
  Gaussian input                   .gjf .com .gau      orders, if Geom=Connectivity
  Gaussian formatted checkpoint    .fchk .fch          none
  MDL Molfile V2000                .mol                orders
  MDL SD file                      .sdf .sd            orders
  Tripos MOL2                      .mol2               orders
  PDB                              .pdb .ent           connectivity only

When a file holds no bonds, they are detected from the distances (the 3D
viewer's rule) and all come in as single bonds: set double, triple and
resonance bonds by clicking them before pre-optimizing, or they relax to
single-bond lengths. An aromatic bond (MOL type 4, MOL2 'ar') becomes a
resonance bond.

Only the first structure is read from a trajectory, a multi-record SD file, a
multi-model PDB or a linked Gaussian job; the import dialog says so. Gaussian
Units=Bohr, freeze codes, fragment and ONIOM labels are understood; dummy and
ghost atoms (X, Bq) are skipped. Not supported, with a message saying why:
Z-matrix input, Geom=Check inputs (import the .fchk instead), MOL V3000,
Gaussian .log output, binary .chk files, CIF and HyperChem .hin. A malformed
file is refused with the line at fault and the drawing is left unchanged.
Files of more than 1000 atoms belong in the 3D viewer, not on the canvas.

SAVING THE STRUCTURE

'Save Frame' writes the structure on the canvas - the optimized geometry after
a pre-optimization, the drawing otherwise - in Angstrom, centred on the origin.
Choose the format in the list beside it; XYZ is the default. MOL, SDF and MOL2
keep the bond orders (resonance bonds as aromatic), the Gaussian input keeps
them in a Geom=Connectivity section, PDB keeps the connectivity only and XYZ
keeps no bonds. If you type a file name ending in another supported extension,
that format is written instead, so the content always matches the name.

The Gaussian input is a template: route '#P B3LYP/6-31G(d) Opt
Geom=Connectivity', charge 0 and the lowest multiplicity the electron count
allows (1 if even, 2 if odd). Check the charge, multiplicity and route before
running it.

SELECTING AND MOVING ONE MOLECULE

When the canvas holds several separate molecules, one can be moved on its own:

  . Shift + click an atom or a bond   select its whole molecule (orange halo)
  . Shift + click empty space         clear the selection ('Deselect' too)
  . Ctrl + drag                       move the selected molecule
  . Ctrl + right-drag                 turn it about its own centre

The molecule moves rigidly - its bond lengths and angles never change - and
every other molecule stays where it is. Each drag is one Undo step. A move is
refused (the status line says why) when nothing is selected, when the
selection has since been bonded to another molecule, or when a frozen
parameter links it to another molecule. Ctrl + right-click never deletes.

MEASURING

Click atoms in order (no drag): 2 atoms give a bond length in A, 3 a bond
angle in degrees (the second atom is the vertex), 4 a dihedral angle in
degrees (IUPAC sign). Picked atoms get a magenta ring and their order #1-#4;
the value is shown on the canvas and in the Measure panel. Clicking a picked
atom again unpicks it, a fifth atom starts a new measurement, and 'Clear'
drops the picks. A measurement is never an edit.

SETTING A VALUE

'Edit value...' opens a dialog with the picked atoms, the current value and
its unit. Type the new value and press Apply (or Enter). One side of the
molecule moves rigidly: the second atom's side along a bond, the third atom's
side about the vertex of an angle, the fourth atom's side about the central
bond of a dihedral. The edit is refused, with the reason, for a value out of
range (a length must be 0.3-20 A, an angle more than 0 and at most 180), a
ring bond (no side can move alone), atoms that are not bonded in a chain
(except a distance between two separate molecules, which moves the second
molecule), a dihedral through three atoms in a line, or a change to another
frozen parameter. Undo restores the previous geometry.

FREEZING PARAMETERS

'Freeze' holds the picked length, angle or dihedral at its current value
during pre-optimization; the 'Freeze at the new value' box in the edit dialog
does the same at the typed value. The 'Frozen parameters' list shows each one
(kind, atoms, value); select a row and press 'Remove', or 'Remove all'. Undo
covers freezing and removing too.

Frozen parameters are held exactly at every step of the pre-optimization,
not merely pulled towards their values; the report gives the largest
deviation (about 1e-10). The pre-optimizer cannot hold a (nearly) linear
angle (within 1 degree of 0 or 180) or a dihedral through three atoms in a
line, and frozen values that contradict each other (three lengths no
triangle has) cannot all hold: these are reported, and nothing runs, rather
than being ignored. Deleting an atom removes the frozen parameters that use
it.

ADDING HYDROGENS

'Add hydrogens' completes every atom's valence from its bonds (to the
selected molecule only, if one is selected): C 4, N 3, O 2, halogens 1, ...
with resonance bonds counting 1.5. Existing hydrogens count, so it never adds
duplicates. Atoms whose state is ambiguous are listed and left unchanged:
more bonds than the valence (likely a charge), a bond count between two
valences of S or P, an O or N with half a bond over resonance, an aromatic N
with two resonance bonds (pyridine-like or pyrrole N-H?), and elements with
no valence rule (metals). New hydrogens go to the VSEPR positions at the
reference X-H length; pre-optimize afterwards. Undo removes them.

REPLACING AN ATOM'S ELEMENT

Tick 'Click an atom to replace it with X' (top right of the canvas window;
X is the element selected in the periodic table). While it is on, clicking
an atom gives it that element. The atom keeps its position, its number, its
bonds and their types, and any measurement or frozen parameter that uses it.
Choose another element in the periodic table and keep clicking to replace
more atoms. Each replacement is one Undo step. Anything unusual about the
result is reported in the status line but left as drawn: more bonds than
the element usually forms, a bond type it does not usually form (a double
bond to H - click the bond to change it), or an element with no covalent
radius (it cannot be pre-optimized). Clicking empty space still places an
atom, and dragging still bonds and grows atoms. Untick the box to go back to
picking atoms for measurements.

ATOM NUMBERS

Tick 'Atom numbers' in the View row to show each atom's number (the
numbering used by measurements, frozen parameters and saved files) beside
it in blue. Each number is placed next to its atom where it covers no atom,
no bond, no other number and no measurement text, preferring the side away
from the rest of the molecule (ring atoms are numbered outside the ring).
The numbers are recomputed whenever the drawing or the view changes; while
you drag, they move with their atoms and are rearranged when you release.
This is a view setting, not an edit.

BACKGROUND

The 'Background' list in the Canvas panel changes the canvas colour; or type
#rrggbb in 'Custom' and press Enter. On a dark background bonds are drawn
light. This is a view setting, not an edit.

BRINGING A MOLECULE BACK FROM THE 3D VIEWER

'From 3D viewer' (File row), or 'Bring the 3D molecule to the design canvas'
on the Design tab, copies the frame shown in the 3D viewer to the canvas:
elements, coordinates and the bonds the viewer draws. The viewer stores no
bond orders, so they come in as single bonds - except for a structure sent
there from this canvas, whose bond orders are restored. If the canvas already
holds a drawing you are asked first: Yes adds the molecule beside it, No
changes nothing (press Clear first to replace the drawing).
"""

    help_cube_tab = """CUBE FILES

Shows Gaussian cube files (.cube/.cub) - orbitals, densities, density
differences, potentials, Fukui functions - as isosurfaces and slices in the
3D window, and combines grids.

LOADING

Load cube(s)... reads one or more files. An orbital cube holding several
orbitals becomes one entry per orbital ("name MO 7", "name MO 8"). Cubes in
bohr or in Angstrom, with skewed cells or different spacings per axis, are
all read. The list shows each cube's grid, smallest and largest value and
its integral (sum of the values x the voxel volume: electrons, for a density),
and ends in a Show box: tick it to draw that cube, clear it to hide it. Every
ticked cube is drawn at once, superimposed on the same canvas. New cubes start
ticked. Remove selected, Isosurface and Save act on the cube chosen in the
Isosurface section's Cube list.

Display reopens the 3D window if it was closed (or brings it to the front)
and draws every ticked cube again, with the slice if it is on.

The first cube decides which molecule is shown. With nothing displayed, its
atoms are shown at once. If the viewer already shows the cube's own
molecule (for example after the ESP tab), it is kept without a question;
only a different structure makes you choose whether to replace it with the
cube's atoms. Later cubes never change the
structure; if their atoms differ, the status line says so.

Show molecule hides or shows the atoms and bonds (hidden atoms cannot be
clicked); Show volumetric data hides or shows every surface and the slice.

Background: Background colour... opens the Windows colour picker, starting on
the colour in use; or type a colour name or #rrggbb in the field and press
Enter. The colour applies at once and changes nothing else (the ESP tab's
Canvas background sets the same colour).

ISOSURFACE

Choose the cube, then type the isovalue and press Enter. For signed data
(orbitals, differences) the positive surface is drawn at +isovalue and the
negative one at -isovalue, each in its own colour; Show selects both, only
+ or only -. Density-like cubes (no negative values) start with + only.
Starting isovalues: 0.02 for orbitals and signed data, 0.0004 for densities,
and +/-0.02 a.u. for potential (ESP) cubes - recognised from their header -
because the ESP decays slowly: at small values its surface lies outside the
grid box. When a surface reaches the edge of the grid it is cut open there
(flat walls, torn edges) and the status line says so: raise the isovalue.
Colours are names (Blue, Red, Green, Yellow, Orange, Cyan, Magenta, Purple,
White, Grey) or #rrggbb. Opacity below 1 makes the surface translucent;
Visible hides one cube without removing it.

ESP CUBES LOAD WITH THEIR DENSITY

An ESP cube on its own can only give surfaces of constant potential
(V = +/-isovalue) - not the ESP tab's picture, which is the electron-density
surface coloured by V. So when you load <name>_ESP.cube and <name>_density.cube
is beside it on the same grid (the ESP tab's Save ESP cube... writes both),
the density cube is loaded too and shown at rho = 0.0004, coloured by the ESP;
the ESP cube's own surfaces start unticked (tick its Show box to see them).
Without a density cube the status line says which file to load.

COLOUR BY ANOTHER CUBE

Colour by colours the chosen cube's surface by another cube's values instead
of solid colours - e.g. the ESP cube on the density surface, the GaussView
ESP picture. The other cube is interpolated at every surface point, so it
need not share the grid; points it does not cover are grey (status line).
Colours run red (most negative) - green (0) - blue (most positive) over
+/- max|value| on the surface; the colour bar is at the bottom of the 3D
window. Untick the colouring cube's Show box to hide its own surfaces.

SLICE

A coloured plane through one cube's grid. Grid axis a, b or c is the cube's
own lattice axis (x, y and z for an orthogonal grid); the slider chooses the
plane. Symmetric colours run blue (-) - white (0) - red (+) over +/- the
largest |value| in the plane; Min to max runs red - green - blue. Export
slice data... writes x, y, z (Angstrom) and the value of every point.

GRID OPERATIONS

A + B, A - B and c x A make a new cube, listed as "(unsaved)" until you save
it. A + B and A - B need identical grids: the same number of points, the same
origin and the same axes; anything else is refused with the reason. If the
two cubes list different atoms the result keeps those of A and you are told.

EXPORT

Save selected cube... writes the cube (bohr, the cubegen/Multiwfn layout).
Export image... saves the 3D window exactly as shown (PNG, TIFF or BMP).

LIMITS

Translucent surfaces are not sorted against each other; the volume does not
move during trajectory playback; very large grids (more than about 250 points
per axis) are slow to mesh and are held in memory.
"""

    help_qtaim = """QTAIM TOPOLOGY ANALYSIS

Bader's Quantum Theory of Atoms in Molecules applied to the Total SCF Density
of a Gaussian formatted checkpoint (.fchk / .fch), with Multiwfn's algorithms
and default parameters (Multiwfn main function 2, manual 3.14).

CRITICAL POINTS

Points where grad rho = 0, classified by the signs of the Hessian eigenvalues
lambda1 <= lambda2 <= lambda3:
  (3,-3) nuclear (NCP): a maximum, at (or very near) a nucleus
  (3,-1) bond (BCP): between two bonded atoms
  (3,+1) ring (RCP): inside a ring
  (3,+3) cage (CCP): inside a cage
They are found by Newton iterations started from the nuclei, the midpoints of
atom pairs, triangle centres and tetrahedron centres (Search switches). Atom
combinations farther apart than the vdW cutoff factor x the sum of their vdW
radii are skipped. A molecule must satisfy the Poincare-Hopf rule
n(3,-3) - n(3,-1) + n(3,+1) - n(3,+3) = 1; if it does not, some points are
missing: add search modes, lower the step-size scale or set a trust radius.

PROPERTIES (a.u.)

rho, its Laplacian, the Hessian eigenvalues, the ellipticity
eps = lambda1/lambda2 - 1, eta = |lambda1|/lambda3, and the energy densities:
  G  Lagrangian kinetic energy density (positive definite)
  K  Hamiltonian kinetic energy density, K = G - lap/4
  V  potential energy density, V = -G - K (local virial theorem)
  H  total energy density, H = G + V = -K
plus |V|/G and H/rho, the usual bond-type indicators.

PATHS

Bond paths climb the density gradient from each (3,-1), displaced along the
eigenvector of lambda3, to the two (3,-3) it joins; their atoms label the BCP
(e.g. O1-H2). With cage points, ring paths descend from each (3,+1) to a
(3,+3). Paths are evenly spaced points (Step); a path longer than
Max points is dropped and reported.

RESULTS

<name>_QTAIM.txt is written after every run (output folder, or the folder of
the .fchk). Display draws the critical points (magenta / orange / yellow /
green, Multiwfn's colours) and the paths (brown bond paths) in this viewer's
3D window; selecting a row of the table highlights that point. Canvas sets
the 3D window's background (the Molecular Design Canvas presets or any
#rrggbb), the molecule style (Line, CPK, vdW or Design style - the canvas look)
and independent element-symbol and atom-number labels, shared with the
Display tab. In CPK and Design style the style menu also offers Increase
atom size and Decrease atom size (x1.2 per step, 0.2-5; the Display tab's
Atom scale follows). Export 3D image saves the window as shown. Plot 2D map
draws a Multiwfn-style plane map in the interactive plot viewer: rho
contours (1, 2, 4, 8 x 10^n a.u.), gradient lines, interbasin lines, bond
paths and the critical points within 0.5 bohr of the plane. Its data are
saved as <name>_QTAIM_map.json, which Plotter (JSON plot type) can reopen;
Export 2D image saves the last map as PNG, SVG, PDF or TIFF.

LIMITATIONS

Total SCF Density only (no correlated or spin densities); .fchk only; no
interbasin surfaces, basin integration (atomic charges, volumes) or random
sphere search; no periodic systems. ECP files: the .fchk has no core density,
so the (3,-3) points of ECP atoms and properties near them are unreliable.
"""

    help_nto = """NATURAL TRANSITION ORBITALS (NTO)

An excitation computed by CIS, TDA or TD (TD-DFT/TDHF) usually mixes several
occupied -> virtual MO pairs. NTOs (Martin, J. Chem. Phys. 2003, 118, 4775)
rotate the occupied MOs among themselves and the virtual MOs among themselves
so that as few pairs as possible describe it: one "hole" (where the electron
leaves) and one "particle" (where it goes) per pair, each pair with a weight.
Multiwfn's definition is used (main function 18, subfunction 6; manual 3.21.6).

INPUT (two files of the same Gaussian job)
  Formatted checkpoint   the .fchk / .fch (formchk name.chk name.fchk): MOs and
                         basis set.
  Excitation file        the Gaussian output (.log / .out) of the CIS, TDA or
                         TD job. Add IOp(9/40=4) to the route, e.g.
                           # PBE1PBE/6-31G* TD(NStates=5) IOp(9/40=4)
                         Without it Gaussian prints only coefficients above 0.1
                         and the NTOs are approximate (a NOTE says so). Choosing
                         the .fchk fills in <name>.log / <name>.out beside it.
                         Multiwfn's plain-text format ("Excited State n mult eV"
                         then "i -> a coefficient" lines) is also read.
  Load reads both files, checks that they belong together (atoms, geometry,
  basis, electrons) and lists the excited states. An excited-state
  optimisation output is fine: its last excitation block is used.

METHOD
  T[i,a] = coefficient of i -> a for the chosen state (excitations only: the
  "<-" de-excitations of TD are ignored, as in Multiwfn and Gaussian), then
  T = U S V^T. Hole k = occupied MOs x column k of U, particle k = virtual MOs
  x column k of V, weight k = f x S_k^2 with f = 2 for a closed-shell reference
  (Gaussian normalises its coefficients to 0.5) and 1 per spin otherwise.
  Weight x 100 = percent of the excitation carried by that pair. CIS/TDA
  weights sum to 1; TD weights can sum slightly above 1 (well above 1 means
  the TD result is unreliable - try TDA). Open shell: alpha and beta NTOs are
  computed separately and listed together; the largest weight says which spin
  is excited.

RESULTS
  Run writes <name>_state<n>_NTO.txt (output folder, or the folder of the
  .fchk): Multiwfn's normalisation check, the pairs with weight >= 0.0001, the
  hole/particle MO numbers they take in the exported .fchk and their
  composition in the canonical MOs. If no pair is above 0.5 the transition is
  not one hole -> particle pair (a NOTE says so).
  Display draws the chosen pair: Hole, Particle or both, +/- isosurfaces of the
  orbital (default isovalue 0.02 a.u.; hole +/- blue/red, particle +/-
  green/yellow; names or #rrggbb, Enter applies). The orbitals are computed
  exactly on a grid (default spacing 0.2 bohr) that grows until they are below
  isovalue/10 on every face. The overall sign of each pair is arbitrary (here:
  the hole's largest MO coefficient is positive), and equal-weight pairs may
  come out as any rotation of each other - both as in every NTO program.

SPECTRUM
  Plot Spectrum draws EVERY state of the excitation file (not only the chosen
  one) as GaussView does: oscillator-strength sticks f at each wavelength
  (right axis, labelled "n: label") over the broadened absorption curve
  epsilon (L mol^-1 cm^-1, left axis): one Gaussian band per state in
  wavenumbers, eps = sum 1.3062974e8 f / sigma exp(-((nu - nu_i)/sigma)^2).
  Peak half-width (eV) is the half width at half height (blank = 0.333 eV,
  GaussView's default, i.e. sigma = 0.4 eV). The data and settings are saved
  as <name>_UVVis.json in the output folder (states with number, label, eV,
  nm and f; broadening; the curve) and open in the interactive plot viewer;
  Plotter (JSON plot type) reopens the file later. It needs the Gaussian
  output: a plain-text file has no oscillator strengths.

EXPORT (to the output folder)
  Export cubes      <name>_state<n>_NTO<k>_hole.cube and _particle.cube
                    (open shell: _NTO<k>_alpha_hole.cube ...) for the chosen
                    pair, or every listed pair with "All listed pairs".
  Export NTO .fchk  <name>_state<n>_NTO.fchk: the input file with the MOs
                    replaced by the NTOs and the orbital energies by the
                    weights (Multiwfn's layout: dominant hole at the HOMO's
                    place, dominant particle at the LUMO's). Open it in
                    GaussView, Multiwfn or with cubegen.
  Send to Cube tab  the displayed pair's two orbitals as unsaved Cube-tab
                    entries (slices, A - B, saving).
  Export 3D image   the 3D window exactly as shown.

LIMITATIONS
  Gaussian files only (no ORCA, CP2K, GAMESS); no spin-flip TD; no
  restricted open-shell (ROHF/ROKS) references; single-reference methods only
  (not EOM-CC, CASSCF); no X+Y transition density; no excited-to-excited
  state NTOs; basis functions up to g. Hole-electron analysis is in the
  Excitation tab.
"""

    help_orbitals = """MOLECULAR ORBITALS (Orbitals tab)

Draws the molecular orbitals (MOs) of a Gaussian SCF calculation one at a
time, as GaussView's MO editor does: the + and - phases of the orbital as two
isosurfaces of different colours, or its density |phi|^2 as one surface.

INPUT
  Formatted checkpoint   the .fchk / .fch of any Gaussian SCF job (HF or DFT;
                         the ground-state MOs of a TD/CIS job too):
                           formchk name.chk name.fchk
  Supported: restricted closed shell (RHF/RKS: one MO set, occupancy 2/0),
  unrestricted (UHF/UKS: alpha and beta sets, occupancy 1/0 each; choose the
  set with Spin) and restricted open shell (ROHF/ROKS: one set, occupancy
  2/1/0). Basis functions up to g. Load reads the file and lists the MOs.

ORBITALS
  The table lists every MO: number (Gaussian's and GaussView's numbering),
  label counted from the HOMO (HOMO-1, LUMO+2, ...), occupancy and energy in
  Hartree and eV. Click a row, or use HOMO, LUMO, Previous and Next. For an
  unrestricted file the MO number is kept when the spin changes, so alpha n
  and beta n can be compared. Energy levels opens the MO energy diagram in
  the interactive plot viewer (occupied solid, virtual dashed, degenerate
  levels side by side, HOMO-LUMO gap marked) and saves it as
  <name>_MO_levels.json; Plotter (JSON plot type) reopens it.

DISPLAY
  Display computes the selected orbital and opens the 3D window. After that,
  every choice (another MO, spin, surface, grid, isovalue) redraws by itself.
  Surface      Orbital phases: + and - isosurfaces at +/- isovalue (default
               0.02 a.u., GaussView's). Orbital density: |phi|^2 at its own
               isovalue (default 0.0004 = 0.02^2, the same envelope).
  Grid quality Coarse, Medium (default), Fine = 3, 6, 12 points per bohr, as
               cubegen's grids; Custom = the typed spacing in bohr. The grid
               grows until the orbital is below isovalue/10 on every face;
               every value is computed exactly. Diffuse virtual orbitals need
               large grids: a coarser grid or a higher isovalue helps.
  Style        Solid, Transparent (with the Transparency slider) or Mesh
               (contour lines on the surface, GaussView's mesh). This is the
               viewer's canvas-wide surface style, the same setting as the
               Display tab's Surfaces row: changing it here changes it there
               and for every surface drawn (Cube, ESP, NTO, Excitation).
  Colours      positive red, negative green by default (GaussView's); names
               or #rrggbb, Enter applies. |phi|^2 uses the positive colour.
  The phase signs are the .fchk coefficients as written, so the colours match
  GaussView and cubegen for the same file. The overall sign of an orbital is
  arbitrary in any program: a calculation repeated on another computer may
  swap the two colours. The last three orbitals computed are kept, so going
  back and forth with Previous/Next is instant.

EXPORT (to the output folder, or the folder of the .fchk)
  Export cube          the selected orbital on the chosen grid:
                       <name>_MO<n>.cube (unrestricted: _MO<n>_alpha.cube
                       ...; |phi|^2: ..._density.cube).
  Orbital range        one cube per orbital of e.g. HOMO-2:LUMO+2 or
                       20-25, 30, all on one grid (so the Cube tab can add or
                       subtract them); at most 50 at a time.
  Send to Cube tab     the displayed orbital as an unsaved Cube-tab entry.
  Export 3D image      the 3D window exactly as shown.
  Export energy table  <name>_MO_energies.txt: every MO with spin, occupancy,
                       label and energy (Hartree, eV), HOMO, LUMO and gap in
                       the header.

LIMITATIONS
  Gaussian .fchk files only (no .wfn, .molden or .log); SCF orbitals only
  (natural orbitals are not recognised: their occupation numbers are not
  read); one orbital at a time; no orbital composition. Note:
  for ROHF jobs G09's formchk writes the alpha density as "Total SCF Density";
  this tab does not use it, but density-based tabs (ESP, QTAIM) then see only
  the alpha electrons.
"""

    help_excitation = """ELECTRON EXCITATION ANALYSIS (Excitation tab)

Characterises one excited state of a CIS, TDA or TD (TD-DFT/TDHF) calculation
with Multiwfn's electron excitation analyses (main function 18; manual 3.21):
where the excited electron comes from (the hole) and where it goes (the
electron), how far apart and how overlapped they are, which MOs, atoms and
fragments carry them, and a classification of the excitation. Multiwfn itself
is not needed: everything is computed here and was checked against it.

INPUT (two files of the same Gaussian 09/16 job, as in the NTO tab)
  Formatted checkpoint   the .fchk / .fch (formchk name.chk name.fchk).
  Excitation file        the Gaussian output (.log / .out) of the CIS/TDA/TD
                         job, run with IOp(9/40=4), e.g.
                           # CAM-B3LYP/6-31G(d) TD(NStates=5) IOp(9/40=4)
                         Without it Gaussian prints only coefficients above
                         0.1 and the indices are wrong (the normalisation
                         check in the report shows it). Multiwfn's plain-text
                         "Excited State" format is accepted too.
  Load lists the states; choose one and press Run. The report
  <name>_state<n>_excitation.txt is written to the output folder.

OPTIONS
  Atom partition   Mulliken-like (fast; unreliable with diffuse functions)
                   or Hirshfeld (robust; elements H-Ar, all-electron bases).
  Fragments        e.g. "11-13; 1-10; 14-16" (1-based atoms, ';' between
                   fragments; atoms left out form 'Rest'). Enables IFCT:
                   electrons transferred between fragments, CT% and LE%.
  Exact Coulomb    also the Coulomb attraction of the hole and electron
                   densities themselves; the C-function value (what
                   Multiwfn's option 18 computes) is always given. Two
                   checkboxes, only one at a time (ticking one disables
                   the other):
                     fast     coarser grid (40 x 110 points per atom),
                              negligible points skipped: about 10x faster,
                              relative error about 1e-4;
                     precise  the full 75 x 434 grid (slower).
                   Neither ticked: the exact value is not computed.

THE DESCRIPTORS (lengths in Angstrom)
  D index      distance between the hole and electron centroids (CT length).
  t index      D - H_CT: positive when hole and electron are separated along
               the CT direction, negative when they overlap.
  Sr, Sm       overlap of hole and electron (integral of sqrt(hole x electron)
               and of min(hole, electron)); Sr runs from 0 to 1.
  sigma, H     RMSD (spatial extent) of hole and electron and their mean.
  Delta sigma  RMSD of the electron minus that of the hole: large for
               Rydberg and centrosymmetric CT excitations.
  HDI, EDI     hole / electron delocalization indices: smaller = more spread.
  Delta_r      K^2-weighted distance between the MO centroids of each pair
               (Guido et al. 2013); CT-like above 2.0 A.
  Lambda       K^2-weighted overlap of |phi_i| and |phi_a| (Peach et al.
               2008); low values (< 0.3) flag CT / low-overlap excitations.
  Ghost-hunter index  lower bound of a CT excitation energy (Campetella et
               al. 2017); E below it is a necessary sign of a ghost state.
  Transition dipole and f, checked against the values in the Gaussian log.

CLASSIFICATION (first matching rule)
  1 Undetermined   normalisation or integrals off by more than 0.01.
  2 CT             D >= 2.0 A and t > 0.
  3 Rydberg-like   Delta sigma >= 1.0 A, D < 2.0 A and >= 50 % of the
                   electron on diffuse basis functions.
  4 Possible centrosymmetric / multidirectional CT
                   D < 2.0 A, t <= 0, Delta sigma >= 1.0 A, Sr >= 0.3
                   (confirm with fragments).
  5 LE             D < 2.0 A, t <= 0, |Delta sigma| < 1.0 A, Sr >= 0.3.
  6 Intermediate   anything else; the conflicting indicators are named.
  The 2.0 A (Guido), 0.3 (Peach) and t sign (Multiwfn) come from the
  literature; the Delta sigma and diffuse-electron thresholds are heuristics
  of this program. Delta_r and Lambda are reported as independent checks.
  With fragments, an IFCT-based assignment is added (it depends on the
  fragments). The orbital character (pi->pi*, n->pi*, MLCT...) is never
  assigned: look at the hole/electron isosurfaces or the NTOs.

DISPLAY
  Show         hole and electron, hole, electron, Sr overlap, charge density
               difference (electron - hole), transition density, or the
               smooth C_hole / C_ele functions; spheres mark the hole and
               electron centroids and an arrow the CT direction.
  Isovalue     blank = 0.002 a.u. (transition density 0.001), as Multiwfn.
  Grid spacing blank = 0.2 bohr; every grid value is computed exactly.

EXPORT
  Export cubes      the shown quantities as cube files.
  Send to Cube tab  the shown quantities as unsaved Cube-tab entries.
  Export 3D image   the 3D window exactly as shown.
  Plot heat map     atom or fragment composition (hole/electron/overlap),
                    the IFCT matrix or the atom-atom CT matrix, opened in the
                    plot viewer (also saved as JSON for the Plotter).

LIMITATIONS
  Unrelaxed densities from the configuration coefficients (Multiwfn's
  definition); Gaussian files only; no spin-flip TD, ROHF/ROKS references or
  multi-reference methods; no magnetic transition properties; basis
  functions up to g.
"""

    help_esp_surface = """ELECTROSTATIC SURFACE POTENTIAL (ESP)

Maps the molecular electrostatic potential V(r) onto an electron-density
isosurface, shows it colour-coded in this viewer's 3D window and lists the surface
maxima and minima - the quantitative molecular surface analysis of
Multiwfn (Lu & Chen, J. Mol. Graph. Model. 2012, 38, 314), drawn the way
GaussView 6 draws a mapped ESP.

INPUT
  A Gaussian formatted checkpoint, .fchk or .fch (formchk name.chk name.fchk).
  The 'Total SCF Density' stored in it is the density used, for both the
  surface and the potential. Open-shell files work: the total density is
  what the ESP needs.

TWO DIFFERENT QUANTITIES - do not confuse them
  Surface definition : electron density rho(r), in a.u. (e/bohr^3). The
                       isovalue picks WHERE the surface is. Default 0.000400
                       (GaussView's default); 0.001 is the classic
                       Bader van der Waals surface.
  Mapped property    : electrostatic potential V(r), in a.u. (Hartree/e)
                       or kcal/mol. It is evaluated ON that surface and
                       is what the colours and the extrema report.

SETUP
  Isovalue(s)     One or several, separated by commas or spaces
                  (e.g. 0.0004, 0.001, 0.002). Blank = 0.000400.
  Grid spacing    Spacing of the density grid the surface is built from,
                  in bohr. Blank = 0.25 (Multiwfn's default for the ESP).
                  Smaller is smoother and slower.
  ESP engine      Built-in exact: analytic integrals in this program.
                  Gaussian cubegen: Gaussian's own program, if installed
                  (give its path). If cubegen fails the built-in engine is
                  used and the summary says so.

HOW THE SURFACE AND THE EXTREMA ARE FOUND (Multiwfn's procedure)
  1. rho is computed on a cubic grid that encloses the whole surface.
  2. The isosurface is triangulated by marching tetrahedra; each surface
     point is refined by 3 bisections of the exact density.
  3. Surface points closer than half the grid spacing are merged, and
     points joined to only 2 or 3 neighbours are removed.
  4. V(r) is computed exactly at every remaining surface point.
  5. A point is a LOCAL MINIMUM when its V is strictly lower than at every
     neighbouring point AND every neighbour of those neighbours (two rings);
     a LOCAL MAXIMUM likewise, strictly higher. Equal values give no
     extremum, and nearby extrema are never merged automatically.
     The GLOBAL minimum/maximum is the lowest/highest point of the surface.
  Extremum positions are surface-point positions (not interpolated).

OUTPUT  (next to the .fchk unless another folder is chosen)
  <name>_ESP_extrema.txt  every extremum of every surface: rho isovalue,
  minimum/maximum, global/local, V in a.u. and kcal/mol, x y z in Angstrom
  and the nearest atom. 1 a.u. = 627.5094740631 kcal/mol (CODATA 2018);
  Multiwfn prints with 627.51, a difference below 1e-6.

ESP CUBE
  Save ESP cube... writes V(r) in a.u. on the run's density grid (same box
  and spacing) as a Gaussian cube. The save dialog suggests
  <name>_ESP.cube in the output folder; choose any folder and name. With
  'Also save the electron density cube' on (default), rho(r) on the same
  grid is written beside it as <name>_density.cube - the pair GaussView or
  VMD use for an ESP-mapped density surface. V is computed at every grid
  point (seconds for a small molecule). A grid point exactly on a nucleus,
  where V is infinite, is evaluated 0.001 bohr away (the status line says
  so).

3D WINDOW  (the 3D Molecular Viewer's own window)
  Show surface draws the surface with the .fchk molecule. If the viewer
  shows a different structure you are asked once per run whether to replace
  it; No keeps it and draws the surface in the .fchk coordinates.
  Colour bar across the top, GaussView style: red = most negative,
  green = zero, blue = most positive, over a symmetric range +/- max|V|
  of the shown surface. Rotate with the left mouse button, zoom with the
  wheel. Markers: cyan = minimum, orange = maximum (larger = global); the
  number is the row in the extrema file.
  Canvas background (Results): Black (default), White, Dark grey or
  Light grey, applied at once; the colour-bar text turns black on a light
  background.
  Export image... (Results) saves the 3D canvas exactly as shown - same
  orientation, zoom, framing, colours and background, at the window's pixel
  size, without the window frame. The view is not changed. Open the window
  with Show surface first. Formats: PNG (default), TIFF, BMP (lossless).
"""

    help_fukui = """FUKUI FUNCTION ANALYSIS
Fukui functions show where a molecule's electron density changes most when
it gains or loses an electron. They INDICATE likely reactive regions; they do
not predict reaction outcomes (sterics, solvent, kinetics are not included).

  f+(r) = rho(N+1) - rho(N)        large: susceptible to NUCLEOPHILIC attack
  f-(r) = rho(N) - rho(N-1)        large: susceptible to ELECTROPHILIC attack
  f0(r) = [rho(N+1) - rho(N-1)]/2  large: susceptible to RADICAL attack
  dual descriptor DD = f+ - f-     > 0 nucleophilic, < 0 electrophilic attack
  (compare sites by how positive/negative DD is, not only by its sign)

WHAT TO PREPARE (Gaussian)
  1. Optimize the N state (the molecule as it reacts) and run a frequency job.
  2. At that SAME geometry run three single points with the SAME method and
     basis set: N, N+1 and N-1. Do not re-optimize the ions.
     Neutral closed shell: N 0 1, N+1 -1 2, N-1 1 2.
     Neutral radical:      N 0 2, N+1 -1 1, N-1 1 1 (check other spins for
     transition-metal systems).
  3. formchk each .chk to .fchk and select the three files here.
  Inputs > Gaussian 16 Input Builder, job type "Fukui functions", writes
  steps 1-3 for Gaussian 16 (one linked job: Opt on N, then Geom=Check
  single points on N+1 and N-1, plus a formchk script); choosing its
  <name>_N.fchk here fills in the other two.

CONDENSED (per-atom) INDICES
  f-_A = q_A(N-1) - q_A(N), f+_A = q_A(N) - q_A(N+1), f0_A = average,
  CDD_A = f+_A - f-_A, from Hirshfeld charges of the three states, computed
  here (no external program): built-in free-atom densities (UB3LYP/cc-pVQZ,
  elements H-Ar), the same scheme as Multiwfn main function 22, whose values
  they reproduce to about 0.0001 e. Switch them off on the Setup tab for
  speed; for other elements the run continues without them, with a NOTE.

OUTPUTS (next to the N file unless another folder is chosen)
  <name>_Fukui.txt  global indices, condensed table, site ranking, surface
                    extrema of f+, f-, f0, DD on rho(N) = 0.01 a.u., notes
  <name>_fplus.cub, _fminus.cub, _fzero.cub, _dual.cub  (a.u., bohr grid)
                    computed exactly on their own grid: Cube grid spacing,
                    blank = 0.1 bohr (smooth isosurfaces in GaussView or the
                    Cube tab); 0.25 writes the analysis grid, ~15x smaller.
  Show 3D: isosurfaces (blue +, red -), the positive or the negative
  isosurface only, or the function mapped on the rho(N) surface with its
  extrema (cyan minimum, orange maximum).
  Atoms (Results tab): Line, Ball and stick (CPK) or Space-filling (vdW),
  and Show atom numbers (1-based, as in the report); applied at once.
  Selection (Results tab), e.g. a solute among solvent molecules:
  Ctrl+click an atom or Shift+click a molecule in the 3D window, or type
  atoms (1-10, 15) and press Enter; Expand to molecules completes them.
  Show only selected atoms/molecules then draws those atoms, the surface
  triangles nearest to them and their extremum markers (numbered as in the
  extrema file), on the whole system's colour scale. Export image saves
  exactly that view. It is a display filter: the report and files are
  unchanged.

CAVEATS
  Diffuse basis functions with B3LYP-like functionals can make f+ and DD
  over-diffuse; degenerate HOMO/LUMO need N+p/N-q states or orbital-weighted
  Fukui functions. Read the NOTES at the end of the report.
"""

    help_fukui_input = """FUKUI FUNCTIONS JOB TYPE
One Gaussian 16 input with three linked jobs (separated by --Link1--) for a
finite-difference Fukui calculation, plus a script that converts the
checkpoints for Tools > Analysis of Fukui Functions.

  job 1  N    Opt           charge Q      mult. M    %Chk=<name>_N.chk
  job 2  N+p  single point  charge Q - p  mult. M+   %OldChk=<name>_N.chk
                                                     %Chk=<name>_Np1.chk
  job 3  N-q  single point  charge Q + q  mult. M-   %OldChk=<name>_N.chk
                                                     %Chk=<name>_Nm1.chk

Job 1 optimizes the N state from the geometry of the Molecule panel. Jobs 2
and 3 read the OPTIMIZED geometry from <name>_N.chk (%OldChk + Geom=Check,
and by default Guess=Read for the orbitals) and are not re-optimized: the
Fukui functions are derivatives at fixed nuclei. %OldChk is copied into each
job's own %Chk, so <name>_N.chk is never overwritten.

WHAT YOU MUST SUPPLY (cannot be safely defaulted)
  Geometry       Molecule panel: starting structure of the N state.
  Charge of N    Molecule panel; blank = 0 (a .gjf or .fchk sets it).
  Multiplicities of N (Molecule panel), N+p and N-q (Job Type panel): ALL
                 REQUIRED. Spin states are never assumed; the Molecule panel
                 lists the values each electron count allows. Use the
                 lowest-energy spin state of each ion (closed-shell
                 neutral: 1, 2, 2; neutral radical: 2, 1, 1).
  %Mem / %NProcShared  Link 0 panel, for the machine that runs Gaussian.
  Output folder  where the .gjf and .sh files go.

DEFAULTS (editable)
  Choosing this job type switches SCF=Tight and NoSymm on (General panel):
  #P B3LYP/6-31G(d) SCF=Tight NoSymm in all jobs, Opt in job 1, %Mem=2GB,
  %NProcShared=4, p = q = 1, Guess=Read on. NoSymm keeps one orientation.
  Job 1's optimization takes the Optimization options of the Job Type
  panel (minimum only; force constants, Tight, MaxCycles). The title,
  %Chk/%OldChk, Guess, Add. Inp., connectivity, spin prefix and excited
  states are set by the job and greyed out. In Additional Keywords Opt,
  Scan, IRC, Geom=, Guess=, Units=, Gen/GenECP, ECPs and options that read
  extra input are refused; Freq, post-SCF methods (the analysis reads only
  the Total SCF Density) and diffuse basis sets warn. The Fukui job must be
  the only step.

FILES (Save input; relative names, LF line endings)
  <name>_fukui.gjf    the linked job.
  <name>_formchk.sh   formchk <name>_N.chk <name>_N.fchk, and so on.

RUNNING (in the input's folder; under WSL C:\\jobs is /mnt/c/jobs)
  g16 < <name>_fukui.gjf > <name>_fukui.log   (or the cluster's queue)
  bash <name>_formchk.sh
Then open <name>_N.fchk in Tools > Analysis of Fukui Functions: the N+1
and N-1 files are filled in. If one job fails, Gaussian does not run the
jobs after it; the script then reports which .chk is missing.
"""

    help_gaussian_input = """GAUSSIAN 16 INPUT BUILDER
Writes a Gaussian 16 input (Rev. C.01, under WSL or on a Linux cluster), in
the way of GaussView 6.1's Gaussian Calculation Setup: the route line at the
top follows every panel as you change it.

PANELS (of the selected step)
  Job Type   Energy; Optimization (minimum or TS (Berny), force constants,
             Tight, MaxCycles); Frequency (Raman, VCD, Anharmonic);
             Opt+Freq; IRC (direction, force constants, MaxPoints,
             StepSize); Scan (relaxed, Opt=ModRedundant); Stability
             (Stable=Opt); NMR (GIAO, CSGT, IGAIM, All; SpinSpin);
             Geometry optimization + excited states (see below); Fukui
             functions (see below).
             IRC needs force constants: CalcFC, CalcAll or RCFC (Read
             Cartesian FC from checkpoint). Gaussian 16 refuses ReadFC for
             IRC. RCFC reads what a Freq run stores, so put Freq in the TS
             step before it (Opt+Freq); after an Opt-only TS step use CalcFC.
  Method     ground or excited state (TD-SCF, TDA, CIS, ZINDO: number of
             states, Root, Singlets/Triplets/50-50; "Print all excitation
             coefficients" writes IOp(9/40=4), which the NTO and Excitation
             tabs of the 3D viewer need), spin prefix R/U/RO, method family
             and method, basis set (6-31G and 6-311G take the diffuse and
             polarization lists; "Read from checkpoint (ChkBasis)" takes the
             basis set and ECP of the checkpoint a linked step reads),
             empirical dispersion.
  Molecule   geometry (Load geometry... or Cartesian Angstrom lines), where
             this step's geometry comes from, charge, multiplicity, scan and
             freeze lines (helper row: type, atoms, Scan/Freeze, steps, step
             size, Add; or type B/A/D lines).
             Load geometry... reads .xyz, .gjf/.com, .fchk, .mol/.sdf, .mol2,
             .pdb and Gaussian outputs (.log/.out). From an output it takes
             the geometry, charge and multiplicity of the LAST COMPLETED
             optimization (the one followed by "Optimization completed"); in a
             multi-step output, the last step whose optimization completed. An
             output whose optimization never completed (MaxCycles reached, an
             error termination, a job still running) is refused: its last
             geometry is not optimized. A dialog lists notes, e.g. a later
             step's optimization that did not complete.
  Title  Link 0 (%Mem, %NProcShared, %Chk, %OldChk, extra % lines)  General
  (print level, SCF=Tight, SCF=QC, NoSymm, Polar, connectivity, formchk
  script)  Guess  Pop  Solvation (IEFPCM, CPCM, SMD and the solvent)
  Add. Inp. (sections written after the geometry: a Gen basis set, ECPs).
  Additional Keywords: anything the panels do not have. Options of a
  keyword a panel already writes are merged into it (Opt=NoEigenTest);
  the same option with another value (MaxCycles=50 and 100) is an error.

WHAT YOU MUST SUPPLY
  Geometry; multiplicity (never assumed: the Molecule panel lists the
  values the electron count allows); %Mem and %NProcShared for the machine
  that runs Gaussian; the output folder.

LINKED STEPS (--Link1--)
  Add linked step copies the selected step and presets it to continue from
  the checkpoint: Geom=AllCheck, Guess=Read, job type Energy (for example an
  optimization, then a TD-SCF single point on the optimized geometry).
  Choose a step in the Step list to edit it; Remove, Up and Down change the
  list. Every step writes %Chk=<name>.chk unless you change it. A step that
  reads a checkpoint (Geom=Check or AllCheck, Guess=Read, ReadFC, RCFC)
  needs one written by an earlier step, or named in %OldChk. Checkpoint
  names are case-sensitive (the job runs under Linux).

GEOMETRY OPTIMIZATION + EXCITED STATES (job type)
  Two linked steps from one set of panels:
  Step 1  the optimization, with the Method panel's model chemistry, the
          Optimization options (minimum only) and, if "Confirm the minimum
          with frequencies" is on, Opt Freq. It writes %Chk (<name>.chk).
  Step 2  vertical excitations at the optimized geometry, set in the Job
          Type panel: TD-SCF, TDA or CIS; number of states (10), Root,
          Singlets/Triplets/50-50; method family and basis set ("Same as
          optimization" or their own); IOp(9/40=4) (on); Excited-state
          keywords (step 2 only, e.g. Density=Current); its %Chk
          (<name>_excited.chk). It reads the geometry, charge and
          multiplicity with Geom=AllCheck from %OldChk=<name>.chk, which it
          leaves unchanged, and repeats %Mem, %NProcShared, the print level,
          SCF/NoSymm/Polar, the solvation and the Additional Keywords (without
          Opt/Freq). It starts from the optimization's orbitals (Guess=Read)
          only when it uses the same basis set; otherwise from a new guess (a
          warning says so). A Gen/GenECP basis is reused with ChkBasis.
  Restricted-open (RO) references and Compound methods are refused. If the
  optimization fails, Gaussian stops before step 2.
  For the Excitation (or NTO) tab of the 3D viewer, open <name>_excited.fchk
  (made by <name>_formchk.sh from the binary <name>_excited.chk) and give it
  <name>.log, the output of both steps; the tab finds it by itself.

OPEN INPUT...
  Reads a .gjf/.com/.gau back into the panels, every step. Keywords no
  panel has go to Additional Keywords and extra sections to Add. Inp., so
  saving again keeps them. Z-matrices, per-fragment charges and freeze flags
  inside the coordinates are refused; notes list what was adapted (an
  absolute %Chk path, a title with characters Gaussian forbids).

FILES (Save input; relative names, LF line endings)
  <name>.gjf          the input (Fukui functions: <name>_fukui.gjf).
  <name>_formchk.sh   formchk of every checkpoint the job writes.

RUNNING (in the input's folder; under WSL C:\\jobs is /mnt/c/jobs)
  g16 < <name>.gjf > <name>.log   (or the cluster's queue)
  bash <name>_formchk.sh
Then open the .fchk in the 3D Molecular Viewer (Orbitals, ESP, QTAIM, NTO
and Excitation tabs).

""" + help_fukui_input

    help_gqteashmd_input = """GQTEASHMD INPUT BUILDER

Writes the input file of gqteashmd, the group's surface-hopping molecular dynamics program
(gqteashmd 0.5.0, Linux/WSL), and checks that gqteashmd will accept it.

1. Load geometry...: any structure file the app reads (.xyz, a Gaussian input or output, .fchk,
   .pdb, .mol, .sdf). Its charge is taken when the file gives one. gqteashmd takes closed-shell
   singlet molecules only (multiplicity 1).
2. Fill the tabs. Every key of the gqteashmd input is there with gqteashmd's default, except
   total_cores and total_memory_mb, which gqteashmd has no default for: the builder fills them
   from this PC. The Advanced box at the bottom of each tab holds the keys most runs leave alone.
   Choices are dropdowns. The form restricts some choices (for example, no 'nacdr' couplings
   without CASSCF, hopping = fssh and ekin_correction = parallel_nac only with coupling = nacdr,
   and only the spin-orbit settings when triplets are in the dynamics) and the checks catch the
   rest (for example, a tmax_fs that is not a multiple of dt_fs).
3. Preview shows the file and any warnings; Save writes <name>.toml and <name>.xyz into the output
   folder (UTF-8, Linux line endings) and reads the file back to check it.
4. Validate with gqteashmd (optional, needs WSL with gqteashmd installed) runs
   'gqteashmd validate' on the saved file and shows its answer.

Include the [dynamics] table (Dynamics tab): switched off, no [dynamics] table is written, so
gqteashmd stops after the initial-state selection; the dynamics and analysis stages do not run
and their controls are disabled.

Run length (Dynamics tab): the length of every trajectory, either as a total time (tmax_fs, in
fs, a multiple of dt_fs) or as a number of steps of dt_fs (n_steps, 2 or more): n_steps = 200
with dt_fs = 0.5 is the same run as tmax_fs = 100. Only the chosen key is written (gqteashmd
takes exactly one) and only its field can be edited. n_steps needs gqteashmd 0.4.0 or later;
0.3.0 and earlier refuse it, so keep the total time for them. Open input... selects the choice
from the key the file holds.

Geometry analysis (Analysis tab): each row names one internal coordinate for the geometry stage,
which computes it from every trajectory (needs gqteashmd 0.5.0 and the [dynamics] table). Choose a
kind, type a name (letters, digits, _ and -; the column is <kind>.<name>) and the atom numbers.
Atom numbers are 1-based, in the order of the geometry file, separated by blanks or commas.
  bond      2 atoms: the distance, in angstrom.
  angle     3 atoms: the angle at the middle atom, 0 to 180 degrees.
  dihedral  4 atoms: the signed torsion, in (-180, 180] degrees.
  pyramid   4 atoms, the centre atom first and then its 3 neighbours: the angle of the bond to
            the first neighbour with the plane of the centre and the other two, in degrees.
The averages of dihedrals and pyramids use the absolute value. Add row and Remove row change the
list; no rows means no [geometry] table (the default). The checks report a wrong atom count, an
atom below 1, a repeated atom, a bad or repeated name and an atom beyond the loaded geometry.

Validate's fields (Advanced box of the first tab): WSL distribution chooses the WSL
distribution that has gqteashmd; gqteashmd command is typed in WSL before 'validate <file>'.
The default command activates the conda environment gqteashmd-0.5.0
(conda activate gqteashmd-0.5.0 && gqteashmd): edit it to match your install.

Open input... reads an existing gqteashmd .toml back into the form; keys it does not know and
invalid values are listed, never dropped silently.

Where the project runs: gqteashmd refuses a project directory on a Windows drive (/mnt/c) or under
OneDrive. The default, ~/gqteashmd-runs/<name>, is in your Linux home in WSL.

Then, in WSL: cd to the folder of the .toml, run 'gqteashmd validate <name>.toml' and
'gqteashmd run <name>.toml'. The gqteashmd user manual and student guide are on its website.
"""

    help_runatom = """VANDERBILT USPP GENERATOR (runatom, USPP 7.3.6)

Generates an ultrasoft pseudopotential with D. Vanderbilt's program runatom,
which is shipped with gqteaWinToga (Fortran, GPL v2; source in
third_party/uspp-736). No separate installation is needed.

WORKFLOW
1. Choose a job folder (Browse...). Every input and output file is written there.
2. Start from an element (Choose element..., see SUGGESTED VALUES), from a
   library case (Import library case...: the Work/ folder of USPP holds tested
   inputs for 45 elements) or from the Ti example loaded at start.
3. Edit the tabs. Type values separated by spaces; the tool writes them in the
   fixed columns runatom reads, so spacing does not matter.
4. Check runs every test runatom makes before it starts; Run writes the inputs and
   runs: all-electron reference -> pseudopotential generation -> for each test,
   all-electron test configuration -> transferability test.
5. Results shows each stage's time, warnings, the all-electron vs pseudo
   eigenvalue table (differences above 1 mRy are flagged), and a ghost-state
   check. Open .out shows the full report with its plots of log derivatives,
   wavefunctions and Q functions. If a stage fails, Results still shows the
   stages that finished, then "Stopped at <stage>: <reason>", and Open .out
   opens the failed stage's report. A failed transferability test keeps the
   new pseudopotential and its CPMD file: they are written right after the
   generation stage. Every run first deletes the output files of the previous
   one, so nothing in the folder is left over from an earlier run.

SUGGESTED VALUES (Element row)
Choose element... opens a periodic table; click an element up to U (Z = 92) and
every field is filled. Bold elements have tested cases in the library. Every
field stays editable; nothing is filled again while you type. The list beside
the button offers, best first:
- Library cases (45 elements): the case unmodified, PBE first, then PW91, other
  GGA, LDA. When the element has no PBE case, a dialog says which functional
  was loaded.
- Template from <case> (an element without a library case): the All-electron
  tab is computed for the element (below); the Pseudopotential tab is copied
  UNCHANGED from the nearest library element of the same group (nearest
  period; on a tie the heavier one), its valence list moved by the period
  difference. A dialog names the donor and lists every change made: a valence
  shell the element has no electron in is dropped and its projectors keep the
  donor's energy as eeread; ifqopt is set to 3 for PBE (nqf raised to 6 when
  needed); and every problem Check finds. The radii were chosen for the donor:
  a template is a starting point, not a tested pseudopotential. Add tests and
  compare with all-electron results before production use. If the donor's
  valence shells cannot hold the element's (the 4f of Ce-Lu, Pa, U), only the
  radii are copied and the projectors are left blank.
- Computed starter: the All-electron tab only; the radii, projectors and local
  potential are left blank (groups 7 and 18 have no library element, so they
  get only this).
The computed All-electron tab: the neutral atom's ground configuration (NIST,
Madelung otherwise), PBE (exfact 5), scalar-relativistic (irel 2), semicore
(n-1)s and (n-1)p in the valence for groups 1-2 from Na and groups 3-6 from Sc,
and eigenvalue guesses that are runatom's own converged values. Dy, Ho and Er
start as +1 ions (one 6s electron removed): runatom never converges the 4f
state of these neutral atoms. Every starter converges with the shipped
runatom.exe.
If the form was edited by hand, a dialog asks before it is replaced. Undo
defaults brings back the inputs as they were before each of the last 10 fills.

FILES (in the job folder)
<symbol>_ae_<config>.adat/.out/.ae/.atwf/.logd   all-electron run
<symbol>_ps.adat/.out/.uspp/.atwf/.logd          generation; .uspp is the
                                     pseudopotential (binary, gfortran
                                     little-endian records)
<symbol>_ps_formatted.uspp           the same pseudopotential, formatted, for
                                     CPMD (written by USPP's reform)
<symbol>_ae_<name>.adat/.out/.ae/.atwf/.logd     all-electron run of a test
<symbol>_test_<name>.adat/.out/.atwf/.logd       transferability test
.atwf holds the wavefunctions for plotting, .logd the logarithmic derivatives.

USING THE FILE IN CPMD
In &ATOMS, as for every species, the species line is followed by the LMAX line
and then the number of atoms and their coordinates:
  *<symbol>_ps_formatted.uspp FORMATTED
   LMAX=D
   <number of atoms>
   <x y z of each atom>
LMAX is nang - 1 of the generation (s, p and d projectors: nang = 3, LMAX=D).
The &DFT functional must be the one the pseudopotential was generated with
(exfact), e.g. FUNCTIONAL PBE for exfact 5. Put the file in the run directory
or in CPMD's pseudopotential folder (environment variable CPMD_PP_LIBRARY_PATH
or PP_LIBRARY_PATH, depending on the CPMD version; see your CPMD version's
manual).

FIELDS (see also Doc/INPUT_AE, Doc/INPUT_GEN and Doc/TUTORIAL of USPP)
All-electron:  ifprt ifplw ilogd; rlogd emin emax nnt; thresh tol damp maxit;
               z xion exfact (0 CA, -1 Wigner, -2 HL, -3 GL, 1 BLYP, 2 B88,
               3 BP86, 4 PW91, 5 PBE); rmax aasf bbsf irel; one shell per line:
               nnlz wwnl ee (e.g. 320 1.0 -0.2 = 3d, 1 electron, guess -0.2 Ry).
Pseudopotential: ncores nvales nang; Bessel-basis ghost check; keyps (3)
               ifpcor rinner rpcor; rcloc; rc per l; one projector per line:
               l keyee eeread iptype; npf ptryc (when some iptype is 2);
               lloc keyee eloc iploctype; ifqopt nqf qtryc; Q constraints.
Tests:         one per line: name xion nnlz=occupation ...  Shells not listed
               keep the generation occupation. A test you add or change takes
               everything else from the other tabs: its all-electron stage
               uses the All-electron tab (controls, functional, mesh, shells
               and their ee guesses) and its test stage uses the
               Pseudopotential tab's ifprt and ilogd, rlogd emin emax nnt,
               thresh tol damp maxit, Bessel line and ncores nvales nang.
               A test imported with a library case keeps the library's own
               all-electron and test inputs (damp, maxit, ee, ...) as long as
               its row and the generation's shell list are unchanged.

RULES WORTH KNOWING
- GGA functionals (exfact 1-5) need ifqopt = 3; runatom refuses -1, 0, 1 and 2,
  although Doc/TUTORIAL suggests starting with -1.
- The radial mesh may have at most 1000 points (lower rmax or bbsf).
- rlogd must fall on mesh point 10 or above even when no log derivatives are
  asked for (about 2 bohr is safe); runatom stops otherwise.
- ifqopt 2 needs nqf >= 4 and ifqopt 3 needs nqf >= 6 (one more with Q
  constraints), unless every projector has iptype 3.
- File names are limited to 40 characters, so keep the symbol and configuration
  names short.
- A large q-matrix eigenvalue gives a "mild" (> 5) or "severe" (> 20) warning;
  runatom stops above 50.
- If a run reports negative densities, reduce rinner or add Q constraints.
- If a test does not converge ("potential could not be converged"), lower damp,
  the third value of "thresh tol damp maxit", to 0.1-0.2: on the All-electron
  tab when the test's all-electron stage fails, on the Pseudopotential tab
  when its test stage fails (a library test changed on the Tests tab takes
  these values from the tabs).
- The CPMD file name <symbol>_ps_formatted.uspp may have at most 36 characters
  (reform's limit).

Not supported: reference wavefunctions from another configuration (keyee < 0),
Dirac generation (irel 1), UPF export.
"""
