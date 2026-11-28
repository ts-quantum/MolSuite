import pyvista as pv
pv.global_theme.allow_empty_mesh = True
import numpy as np, os
from PySide6.QtCore import QThread, Signal
from PySide6.QtGui import QColor
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures import as_completed

from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment

import math
import os

###### DRAW ########
def get_radius_by_group(atomic_number):
    # Definition of Atom Radii
    groups = {
        (-3,0): 0.13, #Gh, Da, X, Bq
        (1, 1): 0.2,    # Hydrogen
        (2, 2): 0.2,    # Helium
        (3, 10): 0.35,   # 2. Period (Li to Ne)
        (11, 18): 0.45,  # 3. Period (Na to Ar)
        (19, 36): 0.55,  # 4. Period (K to Kr)
        (37, 54): 0.65,  # 5. Period (Rb to Xe)
        (55, 86): 0.75, # 6. Period (Cs-Rn, incl. Pt, Au)
    }
    
    for (start, end), radius in groups.items():
        if start <= atomic_number <= end:
            return radius
    return 0.3  # Default value

def draw_mol(atom_points, atom_types, cpk_colors, cov_radii, default_radius, highlight_ids=[], is_gpaw=False):
    visual_objects = []
    atoms_poly = pv.PolyData(atom_points)
    
    # 1. Generate a luminosity mask for highlights
    is_highlighted = np.zeros(len(atom_points), dtype=bool)
    if highlight_ids:
        is_highlighted[highlight_ids] = True

    # 2. Loop over all Atom Types
    unique_types = np.unique(atom_types)
    for at_type in unique_types:
        r = get_radius_by_group(at_type)
        sphere_source = pv.Sphere(radius=r, theta_resolution=20, phi_resolution=20)
        
        # A) Regular Atoms (not masked)
        mask_normal = (atom_types == at_type) & (~is_highlighted)
        if np.any(mask_normal):
            sub_atoms = atoms_poly.extract_points(mask_normal)
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            color = cpk_colors.get(at_type, "#F9BBBB")
            visual_objects.append((glyphs, {"color": color, "specular": 0.5}))

        # B) Masked Atoms (Highlight)
        mask_highlight = (atom_types == at_type) & (is_highlighted)
        if np.any(mask_highlight):
            sub_atoms = atoms_poly.extract_points(mask_highlight)
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            visual_objects.append((glyphs, {"color": "#DADA32AC", "specular": 0.5})) # Gelb

    # --- Bonds 

    lines = []
    for i in range(len(atom_points)):
        type_i = int(atom_types[i])
        rad_i = cov_radii.get(type_i, default_radius)
        for j in range(i + 1, len(atom_points)):
            type_j = int(atom_types[j])
            rad_j = cov_radii.get(type_j, default_radius) 
            dist = np.linalg.norm(atom_points[i] - atom_points[j])
            corr = 0 if is_gpaw else 0.6
            bd_threshold = rad_i + rad_j + corr 
            if 0.6 < dist < bd_threshold:
                # only indices of linked points are saved
                lines.append([2, i, j]) # 2: line conects two points      
    tubes = None
    if lines:
        # Create PolyData-Object for lines
        bonds_poly = pv.PolyData(atom_points)
        bonds_poly.lines = np.hstack(lines)
        # convert lines into tubes
        tubes = bonds_poly.tube(radius=0.06)
        visual_objects.append((tubes, {"color": "lightgray", "specular": 0.3}))
    
    return visual_objects

###### ALIGNMENT ######
def align_structures(ref_coords, target_coords):
    """Aligns target_coords with ref_coords"""
    # 1.  Centering (Translation to the center of mass).
    centroid_ref = np.mean(ref_coords, axis=0)
    centroid_target = np.mean(target_coords, axis=0)
    
    ref_centered = ref_coords - centroid_ref
    target_centered = target_coords - centroid_target

    # 2. Covariance matrix calculation
    h = target_centered.T @ ref_centered

    # 3. Singular Value Decomposition (SVD)
    u, s, vt = np.linalg.svd(h)
    
    # 4. Calculate Rotation matrix
    r = vt.T @ u.T

    # Special Case: correct for mirroring (Determinant must be 1)
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T

    # 5. Calculate transformed coordinates
    aligned_coords = (target_centered @ r.T) + centroid_ref

    rmsd = np.sqrt(np.mean(np.linalg.norm(ref_centered - target_centered @ r.T, axis=1)**2))

    return aligned_coords, r, centroid_ref,  centroid_target, rmsd

def get_euler_angles(R):
        """
        Extracts Euler angles (XYZ) from a 3x3 rotation matrix R.
        Returns angles in degrees.
        """
        # Calculation of Beta (Y-Axis)
        sy = math.sqrt(R[0,0] * R[0,0] + R[1,0] * R[1,0])
        singular = sy < 1e-6

        if not singular:
            x = math.atan2(R[2,1], R[2,2])
            y = math.atan2(-R[2,0], sy)
            z = math.atan2(R[1,0], R[0,0])
        else:
            # Special Case (Gimbal Lock)
            x = math.atan2(-R[1,2], R[1,1])
            y = math.atan2(-R[2,0], sy)
            z = 0

        # Convert to "°" "Grad"
        return [math.degrees(x), math.degrees(y), math.degrees(z)]

# regular Alignment (no masking)
def find_best_flip_strategy(data0, data1):
        """
        Checks all 4 possible start/end combinations to find the best 
        chronological alignment, including automatic atom mapping.
        """
        # Define the 4 possible connection points
        combinations = [
            ("normal",    data0.atom_points[-1], data1.atom_points[0]),
            ("flip_1",    data0.atom_points[-1], data1.atom_points[-1]),
            ("flip_0",    data0.atom_points[0],  data1.atom_points[0]),
            ("flip_both", data0.atom_points[0],  data1.atom_points[-1])
        ]
        
        best_rmsd = float('inf')
        best_case = "normal"
        best_mapping = None

        for case, c0, c1 in combinations:
            # Perform atom mapping for the current geometry pair
            # This handles different atom orderings automatically
            mapping = find_mapping(c0, c1, data0.atom_types[0], data1.atom_types[0])
            
            # Calculate RMSD after a temporary Kabsch alignment to verify the fit
            _, R, cent0, cent1, rmsd = align_structures(c0, c1[mapping])
            
            # Transform the target coordinates to the reference frame for RMSD check
            aligned_c1 = (c1[mapping] - cent1) @ R + cent0
            rmsd = np.sqrt(np.mean(np.sum((c0 - aligned_c1)**2, axis=1)))
            
            if rmsd < best_rmsd:
                best_rmsd = rmsd
                best_case = case
                best_mapping = mapping

        return best_case, best_mapping, best_rmsd

def transform_trajectory(trajectory_coords, r_matrix, ref_centroid, target_centroid):
    """Applies Transformation on whole trajectory"""
    transformed_traj = []
    for coords in trajectory_coords:
        # 1. Shift to origin (relative to the original target center of gravity).
        centered = np.array(coords) - target_centroid
        # 2. Rotate and shift to the new reference center of gravity
        new_coords = (centered @ r_matrix.T) + ref_centroid
        transformed_traj.append(new_coords.tolist())
    return transformed_traj

def get_min_rmsd_kabsch(coords_A, coords_B):
        """
        Does temporary Kabsch Alignment and returns min.
        RMSD (Root Mean Square Deviation)
        """
        # 1. Center both point sets
        centroid_A = np.mean(coords_A, axis=0)
        centroid_B = np.mean(coords_B, axis=0)
        A_centered = coords_A - centroid_A
        B_centered = coords_B - centroid_B

        # 2. calculate Kabsch-Rotation 
        H = A_centered.T @ B_centered
        U, S, Vt = np.linalg.svd(H)
        R = Vt.T @ U.T

        # Special Case, prevent mirroring
        if np.linalg.det(R) < 0:
            Vt[-1, :] *= -1
            R = Vt.T @ U.T

        # 3. Transform and calculate RMSD
        B_rotated = B_centered @ R
        rmsd = np.sqrt(np.mean(np.sum((A_centered - B_rotated)**2, axis=1)))
        return rmsd

# masked Alignment
def find_mapping(coords_ref, coords_target, types_ref, types_target):
        """
        Finds the optimal assignment (permutation) between two point clouds.
        Based on internal distance fingerprints (rotation-invariant).

        Args:
            coords_ref (np.array): (N, 3) coordinates of the reference framework.
            coords_target (np.array): (N, 3) coordinates of the framework to be mapped.
            types_ref (list/np.array): Atom types (elements) of the reference framework.
            types_target (list/np.array): Atom types of the target framework.
            
        Returns:
            np.array: Index vector to be applied to coords_target.
        """
        # 1. Calculate distance matrices (distances between every atom pair within each system)
        dists_ref = cdist(coords_ref, coords_ref)
        dists_target = cdist(coords_target, coords_target)
        
        # 2. Create fingerprints: Sorted distances for each atom
        # This makes the signature invariant to both indexing and rotation
        sig_ref = np.sort(dists_ref, axis=1)
        sig_target = np.sort(dists_target, axis=1)
        
        # 3. Calculate cost matrix: How similar are the fingerprints?
        # Compare signature of atom i (Ref) with atom j (Target)
        cost_matrix = cdist(sig_ref, sig_target, metric='euclidean')
        
        # 4. Implement type constraints (element validation)
        # If elements do not match, set the cost extremely high to penalize the pairing
        for i in range(len(types_ref)):
            for j in range(len(types_target)):
                if str(types_ref[i]) != str(types_target[j]):
                    cost_matrix[i, j] += 1e6  # Prevents incorrect mapping across different elements

        # 5. Apply the Hungarian Algorithm (Kuhn-Munkres)
        # Finds the pairing that minimizes the total cost (structural differences)
        _, col_ind = linear_sum_assignment(cost_matrix)
        
        return col_ind

def transform_trajectory_masked(trajectory_coords, r_matrix, ref_centroid, target_centroid):
    transformed_traj = []
    for coords in trajectory_coords:
        # 1. Center relative to rigid backbone mass center
        centered = np.array(coords) - target_centroid
        
        # 2. Rotate using transposed matrix and center with respect to backbone of path 1
        new_coords = (centered @ r_matrix.T) + ref_centroid
        
        transformed_traj.append(new_coords)
    return transformed_traj

def bridge_segments(coords_1, coords_2, types, steps=10):
    bridge = []
    bridge_types = []
    c1 = np.array(coords_1)
    c2 = np.array(coords_2)
    for i in range(1,steps +1):
        w = i / (steps+1)
        interp_coords = (1-w) * c1 + w * c2
        bridge.append(interp_coords)
        bridge_types.append(types)
    return bridge, bridge_types

def create_smooth_transition(p0, p1, t0, t1, mapping_pair, rmsd, coords1_rigid,
                             coords2_rigid, types_rigid,rmsd_thr=0.2, bridging_pts=10, is_brigding=True, steps=15):
    indices0, sorted_indices1 = mapping_pair
    transition_points = []
    transition_types = []
    
    # identify fragment indices 
    # p0 uses indices0, p1 uses sorted_indices1
    frag0_idx = [i for i in range(len(t0)) if i not in indices0]
    frag1_idx = [i for i in range(len(t1)) if i not in sorted_indices1]

    # determine direction for phase out (based on p0)
    # use mass center of backbone (from segment 0) as anchor
    geruest_center = np.mean(p0[indices0], axis=0)

    # Direction: from backbone to mass center of mobile fragment
    if len(frag0_idx) > 0:
        frag_center = np.mean(p0[frag0_idx], axis=0)
        direction = (frag_center - geruest_center)
        direction = (direction / np.linalg.norm(direction)) * 10.0 # move 10 Angstrom away
    else:
        direction = np.array([0, 10, 0]) # Fallback if no fragment
    
    if len(frag0_idx) > 0:
        # PHASE OUT: Fragment 0
        # backbone remains at position p0
        for i in range(steps):
            t = i / (steps - 1)
            new_frame = np.array(p0, copy=True)
            if len(frag0_idx) > 0:
                new_frame[frag0_idx] += direction * t
            
            transition_points.append(new_frame)
            transition_types.append(list(t0)) # Types of Segment 0
    
    if rmsd >= rmsd_thr and is_brigding == True:  # smooth transition at juncion in case of high rmsd
        bridge, bridge_types = bridge_segments(coords1_rigid, coords2_rigid, types_rigid, steps=bridging_pts)
        transition_points = transition_points + bridge
        transition_types = transition_types + bridge_types

    if len(frag1_idx) > 0:
        # PHASE IN: Fragment 1 
        # use p1 as basis (is already rotated/aligned)
        # use same direction as before (reversed)
        for i in range(steps):
            t = 1.0 - (i / (steps - 1))
            new_frame = np.array(p1, copy=True)
            if len(frag1_idx) > 0:
                new_frame[frag1_idx] += direction * t 
            
            transition_points.append(new_frame)
            transition_types.append(list(t1)) # Types of Segment 1
        
    return transition_points, transition_types

###### EXPORT #########
def export_pov_header(length, filename="test.inc", object_name="name"):
    base_name=os.path.splitext(os.path.basename(filename))[0]
    with open(filename, 'w') as f:
        f.write(f"""\
// created with MolVista (C) 2026 by Dr. Tobias Schulz
// IRC Trajectory as Array of Molecules
// #include "{base_name}.inc" into povray
// ---- use "object{{{object_name}[i]}}" in code
//declare molecule object array
#declare {object_name} = array[{length+1}];
//
// ---- Atom and Bond Section
//transparency
#declare atom_rad_special = 0.05;
#declare trans_bd = 0;
#declare trans_atom = 0;
//atom radius
#declare atom_rad_h = 0.24;
#declare atom_rad_2 = 0.35;
#declare atom_rad_3 = 0.42;
#declare atom_rad_def = 0.5;
#declare bond_rad = 0.08;
// predefined finishes:
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
// Define Bond Finishes
#declare Fin_Bd_Std = finish {{ phong 0.2 ambient 0.2 }}
// Select bond Finish
#declare BdFinish = Fin_Bd_Std;
// Definde Atom finishes
#declare Fin_Atom_Std = finish {{ phong 0.6 specular 0.4 ambient 0.2 }}
// select Atom Finish
#declare AtomFinish = Fin_Atom_Std;
///////////////////////////////////
        """) 

def export_pov_mol(points, atom_types,cov_radii=None, default_radius=None, 
                   cpk_colors=None,filename="test.inc", object_name="name", idx=0, is_gpaw=False):
    #AtomsGroup
    with open(filename, 'a') as f:
        f.write(f"//Begin of Section {idx}  \n")
        f.write(f"#declare AtomsGroup_{idx} = union {{\n")
        for i, pos in enumerate(points):
            val = int(atom_types[i])
            # Fetch the raw color entry from your global cpk_colors dictionary
            raw_color = cpk_colors[val]
            
            # --- FIX: DETECT AND RE-ORDER 8-DIGIT HEX STRINGS (RGBA -> ARGB) ---
            if isinstance(raw_color, str) and raw_color.startswith("#"):
                clean_hex = raw_color.lstrip('#')
                if len(clean_hex) == 8:
                    # Slices out RRGGBB from the front and AA from the back, 
                    # then rearranges it to Qt's expected #AARRGGBB format
                    rgba_to_argb = "#" + clean_hex[6:8] + clean_hex[0:6]
                    q_color = QColor(rgba_to_argb)
                else:
                    q_color = QColor(raw_color)
            else:
                # Standard X11 string names ("white", "darkgreen") are processed normally
                q_color = QColor(raw_color)
            
            if q_color.isValid():
                # Extract normalized float RGB values directly from the Qt Engine (0.0 to 1.0)
                r = q_color.redF()
                g = q_color.greenF()
                b = q_color.blueF()
                rgb_str = f"<{r:.4f}, {g:.4f}, {b:.4f}>"
            else:
                # Emergency fallback to magenta if an entry is completely unparsable
                rgb_str = "<1.0000, 0.0000, 1.0000>"

            atomic_num = int(atom_types[i])
            match atomic_num:
                case 1: # Hydrogen
                    rad_var = "atom_rad_h"
                case _ if 3 <= atomic_num <= 10: # 2nd period (He-Ne)
                    rad_var = "atom_rad_2"
                case _ if 11 <= atomic_num <= 18: # 3rd period (Na-Ar)
                    rad_var = "atom_rad_3"
                case _: # every other element
                    rad_var = "atom_rad_def"

            f.write(f"  sphere {{ <{pos[0]:.4f}, {pos[1]:.4f}, {pos[2]:.4f}>, {rad_var}\n")
            f.write(f"    pigment {{ color rgb {rgb_str} filter trans_atom }}\n")
            f.write("    finish { AtomFinish }\n")
            f.write("  }\n")
        f.write("}\n")
    #BondsGroup
    with open(filename, 'a') as f:
        f.write(f"#declare BondsGroup_{idx} = union {{\n")
        for i in range(len(points)):
            type_i = int(atom_types[i])
            rad_i = cov_radii.get(type_i, default_radius)
            for j in range(i + 1, len(points)):
                type_j = int(atom_types[j])
                rad_j = cov_radii.get(type_j, default_radius) 
                dist = np.linalg.norm(points[i] - points[j])
                corr = 0 if is_gpaw else 0.6
                bd_threshold = rad_i + rad_j + corr
                # Threshold for Bonds in Angstrom
                if 0.6 < dist < bd_threshold:
                    p1 = points[i]
                    p2 = points[j]
                    f.write(f"  cylinder {{ <{p1[0]:.4f}, {p1[1]:.4f}, {p1[2]:.4f}>, "
                            f"<{p2[0]:.4f}, {p2[1]:.4f}, {p2[2]:.4f}>, bond_rad\n")
                    f.write("    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }\n")
                    f.write("    finish { BdFinish }\n")
                    f.write("  }\n")
        f.write("}\n")
# combine all objects
    with open(filename, 'a') as f:
        f.write(f"""\
// Combine Atoms, Bonds and Mesh 
#declare {object_name}[{idx}] = union {{
    object {{AtomsGroup_{idx}}}
    object {{BondsGroup_{idx}}}
}}
// End of Section {idx}
        """)

### XYZ Split Script ####
def create_split_orca(xyz_path):
    """
    Creates a pre-configured ORCA Python script (_split.py) in the same directory
    as the exported XYZ file for further batch processing.
    """
    if not xyz_path:
        return

    work_dir = os.path.dirname(xyz_path)
    xyz_filename = os.path.basename(xyz_path)
    # split script name, based on xyz file
    script_name = os.path.join(work_dir, f"{os.path.splitext(xyz_filename)[0]}_split.py")

    # f-string template
    template_content = f"""# --- CONFIGURATION: ADJUST BEFORE RUNNING ---
##### created by MolVista (C) 2026 by Dr. Tobias Schulz
##### This Python Script will create a series of ORCA Input files from 
##### a given IRC Trajectory along with a "run_{os.path.splitext(xyz_filename)[0]}_batch.sh" script
### Edit method, basis set, etc. here
charge =''  # e.g. '0'	
mult ='' 	# e.g. '1'		
basis =''   # e.g. 'def2-SVP'
method =''  # e.g. 'HF', 'B3LYP', 'PBE0' or other XC
mem = '2000'
nproc = '8'
### adapt to your specific environment
ORCA_EXE = "/usr/local/orca_6_1_0/orca"
ORCA_2MKL = "/usr/local/orca_6_1_0/orca_2mkl"
# pre-configured by MolVista
inp_file = '{os.path.splitext(xyz_filename)[0]}.xyz' 	

import os, sys

def run_split():
    try:
        with open(inp_file, 'r') as f:
            lines = f.readlines()
    except Exception as e:
        print(f"Error: {{e}}")
        return
    try:
        num_atoms = int(lines[0].strip())
    except:
        print("Error: Invalid XYZ format.")
        return
    block_size = num_atoms + 2
    steps = len(lines) // block_size
    base = os.path.splitext(inp_file)[0]
    wrapper_name = f"run_{{base}}_batch.sh"
    with open(wrapper_name, 'w') as w:
        w.write("#!/bin/bash\\n\\n")
        for i in range(steps):
            label = f"{{base}}_{{i:03d}}"
            inp = f"{{label}}.inp"
            out = f"{{label}}.out"
            xyz_list = lines[i*block_size + 2 : (i+1)*block_size]
            xyz_body = "".join(xyz_list).rstrip()
            body = f\"\"\"! {{method}} {{basis}}

%maxcore {{mem}}
%pal nprocs {{nproc}} end

* xyz {{charge}} {{mult}}
{{xyz_body}}
*
\"\"\"
            #write input file
            with open(inp, 'w') as f_inp:
                f_inp.writelines(body)
			# Commands for shell script
            w.write(f"{{ORCA_EXE}} {{inp}} > {{out}} 2>&1 && \\\\\\n")
            w.write(f"{{ORCA_2MKL}} {{label}} -molden && \\\\\\n")
            w.write(f"mv {{label}}.molden.input {{label}}.molden && \\\\\\n")
            w.write(f"echo 'Frame {{i:03d}} finished.'\\n\\n")
    os.chmod(wrapper_name, 0o755)
    print(f"Done. Created {{steps}} inputs and shell script: {{wrapper_name}}")	

if __name__ == "__main__": 
    missing = [name for name, val in [("Charge", charge), ("Mult", mult), ("Basis", basis), ("Method", method)] if not str(val)]
    if missing:
        print(f"Error: Input missing: {{', '.join(missing)}}")
        sys.exit()
    run_split()
"""
    with open(script_name, 'w', encoding='utf-8') as f:
        f.write(template_content)
    return script_name

def create_split_nw(xyz_path):
    """
    Creates a pre-configured NWChem Python script (_split.py) in the same directory
    as the exported XYZ file for further batch processing.
    """
    if not xyz_path:
        return

    work_dir = os.path.dirname(xyz_path)
    xyz_filename = os.path.basename(xyz_path)
    # split script name, based on xyz file
    script_name = os.path.join(work_dir, f"{os.path.splitext(xyz_filename)[0]}_split.py")

    # f-string template
    template_content = f"""# --- CONFIGURATION: ADJUST BEFORE RUNNING ---
##### created by MolVista (C) 2026 by Dr. Tobias Schulz
##### This Python Script will create a series of NWChem Input files from 
##### a given IRC Trajectory along with a "run_{os.path.splitext(xyz_filename)[0]}_batch.sh" script
### Edit method, basis set, etc. here
charge = ''	# e.g. '0'	
mult = '' # e.g. 'mult 1' for dft or 'singlet' for scf			
basis = '' # e.g. '6-31G'
method_type = '' # or 'scf' or 'dft'
dft_method = '' # e.g. 'xc b3lyp'
method_details =f\"\"\"
 {{dft_method}}
 {{mult}}   
\"\"\"
### directories will be created by the "run_{os.path.splitext(xyz_filename)[0]}_batch.sh" script
work_dir = 'calc'
scr_dir = 'scr'
### adapt to your specific environment
nw_cmd = 'mpiexec -np 8 nwchem'
# pre-configured by MolVista
inp_file = '{os.path.splitext(xyz_filename)[0]}.xyz'	

import os, sys 

def run_split():
    try:
        with open(inp_file, 'r') as f:
            lines = f.readlines()
    except Exception as e:
        print(f"Error: {{e}}")
        return
    try:
        num_atoms = int(lines[0].strip())
    except:
        print("Error: Invalid XYZ format.")
        return
    
    block_size = num_atoms + 2
    steps = len(lines) // block_size
    base = os.path.splitext(inp_file)[0]
    
    wrapper_name = f"run_{{base}}_batch.sh"
    with open(wrapper_name, 'w') as w:
        w.write("#!/bin/bash\\n\\n")
        w.write(f"mkdir -p ./{{work_dir}}\\n\\n")
        w.write(f"mkdir -p ./{{scr_dir}}\\n\\n")
        for i in range(steps):
            xyz_list = lines[i*block_size + 2 : (i+1)*block_size]
            xyz_body = "".join(xyz_list).rstrip()
            body = f\"\"\"Title {{base}}_{{i:03d}}
echo
start {{base}}_{{i:03d}} 

memory 10000 mb

permanent_dir ./{{work_dir}}
scratch_dir   ./{{scr_dir}}

charge {{charge}}
geometry
{{xyz_body}} 
end

basis
 * library {{basis}}
end

{{method_type}}
{{method_details}}
end

task {{method_type}} energy ignore

property
 moldenfile
 molden_norm none
end

task {{method_type}} property ignore 
\"\"\"
            inp = f"{{base}}_{{i:03d}}.nw"
            out = f"{{base}}_{{i:03d}}.out"
            with open(inp, 'w') as f_inp:
                f_inp.writelines(body)
            
            w.write(f"{{nw_cmd}} {{inp}} > {{out}} 2>&1 && \\\\\\n" )
            w.write(f"mv ./{{work_dir}}/{{base}}_{{i:03d}}.molden ./ 2>/dev/null && \\\\\\n")
            w.write(f"echo 'Frame {{i:03d}} finished.'\\n\\n")
    os.chmod(wrapper_name, 0o755)
    print(f"Done. Created {{steps}} inputs and shell script: {{wrapper_name}}")	

if __name__ == "__main__":
    missing = [name for name, val in [("Charge", charge), ("Basis", basis), ("Method", method_type)] if not str(val)]
    if missing:
        print(f"Error: Input missing: {{', '.join(missing)}}")
        sys.exit()
    run_split()

"""
    with open(script_name, 'w', encoding='utf-8') as f:
        f.write(template_content)
    return script_name

def create_split_psi4(xyz_path):
    """
    Creates a pre-configured PSI4-Python script (_split.py) in the same directory
    as the exported XYZ file for further batch processing.
    """
    if not xyz_path:
        return

    work_dir = os.path.dirname(xyz_path)
    xyz_filename = os.path.basename(xyz_path)
    # split script name, based on xyz filename
    script_name = os.path.join(work_dir, f"{os.path.splitext(xyz_filename)[0]}_split.py")

    # f-string Template
    template_content = f"""# --- CONFIGURATION: ADJUST BEFORE RUNNING ---
##### created by MolVista (C) 2026 by Dr. Tobias Schulz
## Psi4 IRC Split Script
## -------------------------
## Performs single-point calculations for each geometry along a provided 
## Intrinsic Reaction Coordinate (IRC) trajectory. 
## Outputs:  
## - .molden files 
## - .fchk files 
## --> can be used in BatchMol to animate ESP, Spin, MOs over a given 
##     trajectory
## Requirements:
## - Must be executed within a Psi4 Conda environment.
### Edit method, basis set, etc. here
charge = '' # e.g. '0'
mult = '' # e.g. '1'
basis = '' # e.g. 'cc-pVDZ'
ref = ''  # e.g. 'rhf', 'rks', 'uhf', 'uks', ...
method = '' # e.g. 'scf', 'pbe0', 'b3lyp', ...
mem = '1000mb'
nproc = 8
#pre-configured by MolVista
xyz_input = '{os.path.splitext(xyz_filename)[0]}.xyz' 

import os, sys
import psi4
psi4.set_memory(mem)
psi4.core.set_num_threads(nproc)

def run_split():
	with open(xyz_input, 'r') as f:
		lines = f.readlines()

	try:
		num_atoms = int(lines[0].strip())
	except: 
		print("Error: Invalid XYZ format.")
		return
	
	block_size = num_atoms + 2
	steps = len(lines) // block_size
	base = os.path.splitext(xyz_input)[0]

	psi4.set_options({{
	     'basis': basis,
	     'scf_type': 'df',
	     'reference': ref,  
	     'g_convergence': 'gau_tight',
	     'guess' : 'read'
	}})
	initial = "".join(lines[2 : block_size])
	mol= psi4.geometry(f\"\"\"
		{{charge}} {{mult}}
		{{initial}}
		units angstrom
		no_reorient
		no_com
		\"\"\")
	
	last_wfn = None

	for i in range(steps):
		xyz_list = lines[i*block_size + 2 : (i+1)*block_size]
		xyz_body = "".join(xyz_list)
		temp_mol = psi4.geometry(f"units angstrom\\n{{xyz_body}}")
		mol.set_geometry(temp_mol.geometry())
		#energy calculation
		if last_wfn is not None:
			energy, wfn = psi4.energy(method, molecule=mol, return_wfn=True, restart_wfn=last_wfn)
		else:
			energy, wfn = psi4.energy(method, molecule=mol, return_wfn=True)
		last_wfn = wfn
		
		psi4.fchk(wfn, f'{{base}}_{{i:03d}}.fchk')
		psi4.molden(wfn, f'{{base}}_{{i:03d}}.molden')
	    
		psi4.core.clean()
	
if __name__ == "__main__":
    missing = [name for name, val in [("Charge", charge), ("Mult", mult), ("Basis", basis), ("Ref", ref), ("Method", method)] if not str(val)]
    if missing:
        print(f"Error: Input missing: {{', '.join(missing)}}")
        sys.exit()
    run_split()
"""
    with open(script_name, 'w', encoding='utf-8') as f:
        f.write(template_content)
    return script_name

#### draw for blender export:
def draw_mol_bld(atom_points, atom_types, cpk_colors=None, cov_radii=None, default_radius=None, is_gpaw=False):
    all_parts = []
    # create PolyData-Object from all points
    atoms_poly = pv.PolyData(atom_points)
    # add atom-tpye as scalar for coloring
    atoms_poly.point_data["colors"] = atom_types
    #sphere as template
    #sphere_source = pv.Sphere(radius=0.3, theta_resolution=20, phi_resolution=20)
    # color mapping:
    # glyph object contains original atom IDs, Lookup Table (LUT) can be used
    # loop over type  
    u_types = np.unique(atom_types)
    for atom_type in u_types:
        color = cpk_colors[atom_type]
        mask = atom_types == atom_type
        if np.any(mask):
            sub_atoms = atoms_poly.extract_points(mask)
            r=get_radius_by_group(atom_type)
            sphere_source = pv.Sphere(radius=r, theta_resolution=20, phi_resolution=20)   
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            
            rgb = (np.array(pv.Color(color).float_rgb) * 255).astype(np.uint8)
            colors_array = np.tile(rgb, (glyphs.n_points, 1))
            glyphs.point_data["RGB"] = colors_array
            all_parts.append(glyphs)
    
    # --- Bonds as single net
    lines = []
    for i in range(len(atom_points)):
        type_i = int(atom_types[i])
        rad_i = cov_radii.get(type_i, default_radius)
        for j in range(i + 1, len(atom_points)):
            type_j = int(atom_types[j])
            rad_j = cov_radii.get(type_j, default_radius) 
            dist = np.linalg.norm(atom_points[i] - atom_points[j])
            corr = 0 if is_gpaw else 0.6
            bd_threshold = rad_i + rad_j + corr
            if 0.6 < dist < bd_threshold:
                # only indices of linked points are saved
                lines.append([2, i, j]) # 2: line conects two points      
    tubes = None
    if lines:
        # Create PolyData-Object for lines
        bonds_poly = pv.PolyData(atom_points)
        bonds_poly.lines = np.hstack(lines)
        # convert lines into tubes
        tubes = bonds_poly.tube(radius=0.06)
        # bond color
        bond_rgb = (np.array(pv.Color("lightgray").float_rgb) * 255).astype(np.uint8)
        tubes.point_data["RGB"] = np.tile(bond_rgb, (tubes.n_points, 1))
        all_parts.append(tubes)
    # merge all meshes
    if not all_parts:
        return None 
    combined = all_parts[0].merge(all_parts[1:])
    return combined

### Export Class for Blender (Multi):
class ExportWorker(QThread):
    progress = Signal(int)  # Signal for progressbar (0-100)   
    finished = Signal(bool, str, str) # Signal, after completion

    def __init__(self, tasks, folder, base_name, obj_prefix, script_name, is_gpaw):
        super().__init__()
        self.tasks = tasks
        self.folder = folder
        self.base_name = base_name
        self.obj_prefix = obj_prefix
        self.script_name = script_name
        self._is_running = True
        self.executor = None
        self.is_gpaw = is_gpaw
 
    def stop(self):
        self._is_running = False
        if self.executor:
            # Stops all tasks that haven't started yet immediately
            self.executor.shutdown(wait=False, cancel_futures=True)

    def run(self):
        length = len(self.tasks)
        completed = 0

        # Execute in parallel
        n_proc = os.cpu_count() or 1
        workers = max(1, n_proc-1)
        with ProcessPoolExecutor(max_workers = workers) as self.executor:
            futures = [self.executor.submit(export_single_frame, t) for t in self.tasks]
            for _ in as_completed(futures):
                if not self._is_running:
                    # 1. HARD SHUTDOWN WITH WAIT=TRUE:
                    # We force the executor to wait until the currently active frames 
                    # are completely written and their pl.close() handles are finished.
                    # cancel_futures=True prevents any NEW frames from starting.
                    self.executor.shutdown(wait=True, cancel_futures=True)
                    
                    # 2. NOW all file locks are released, and it is 100% safe to 
                    # let the GUI delete the folder without any VTK console errors!
                    self.finished.emit(False, self.folder, self.script_name)
                    return
                
                completed += 1
                self.progress.emit(int((completed / length) * 100))
        
        self.finished.emit(True, self.folder, self.script_name)

def export_single_frame(args):
    i, atom_points, atom_types, cpk, radii, def_rad, folder, base_name, obj_prefix, is_gpaw = args
    
    # create geometry mesh
    mesh = draw_mol_bld(atom_points, atom_types, cpk, radii, def_rad, is_gpaw)
    
    # export (needs plotter)
    pl = pv.Plotter(off_screen=True)
    obj_name = f"{obj_prefix}_{i:03d}"
    pl.add_mesh(mesh, name=obj_name, scalars="RGB", rgb=True)
    
    file_path = os.path.join(folder, f"{base_name}_{i:03d}.glb")
    pl.export_gltf(file_path)
    pl.close()
    return file_path

def generate_blender_script_multi(folder, script_name):
    script_path = os.path.join(folder, script_name)
    clean_folder = folder.replace('\\', '/')
    
    blender_script = f"""# created with MolVista by (C) 2026 Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for MolVista Blender Animation
# ==============================================================================
# A) Run This Script in Blender
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' use 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
# 
# B) CLEANUP: Search 'Camera Node' and other empty objects in Outliner -> Select all (A) 
#    -> Right Click -> 'Delete Hierarchy'. This removes Cameras but keeps Meshes.
# ==============================================================================
 
import bpy, os, re

path_to_glb = "{clean_folder}"
extension = ".glb"

# 1. Initial Cleanup - Protects "MASTER" oder "DUMMY" etc.
protected_keywords = ["Camera", "Plane", "Cylinder", "Sun", "World", "TRAJECTORY_CONTROL", "MASTER", "DUMMY"]

# Collect elements to delete
to_delete = []
for obj in bpy.data.objects:
    is_protected = any(p.upper() in obj.name.upper() for p in protected_keywords)
    if not is_protected:
        to_delete.append(obj)

for obj in to_delete:
    try:
        bpy.data.objects.remove(obj, do_unlink=True)
    except:
        pass

# 2. Controller Setup
if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.scene.collection.objects.link(cntrl)
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 3. File Discovery
files = sorted([f for f in os.listdir(path_to_glb) if f.endswith(extension)])

# 4. Import Loop
for i, filename in enumerate(files):
    filepath = os.path.join(path_to_glb, filename)
    bpy.ops.import_scene.gltf(filepath=filepath)
    
    new_objs = [o for o in bpy.context.selected_objects if o.type == 'MESH']
    current_frame = i + 1 

    for obj in new_objs:
        # --- POSITIONING ---
        old_matrix = obj.matrix_world.copy()
        obj.parent = cntrl
        obj.matrix_world = old_matrix

        # --- MASTER MATERIAL LINK ---
        # Wir suchen das Master-Material
        mat = bpy.data.materials.get("MASTER_Molecule")
        if mat:
            obj.data.materials.clear()
            obj.data.materials.append(mat)
            obj.color = mat.diffuse_color

        # --- ANIMATION (Visibility via Scale) ---
        obj.scale = (0, 0, 0)
        obj.keyframe_insert(data_path="scale", frame=current_frame - 1)
        
        # Show Geometry
        obj.scale = (1, 1, 1) if len(obj.data.vertices) > 1 else (0, 0, 0)
        obj.keyframe_insert(data_path="scale", frame=current_frame)
        
        obj.scale = (0, 0, 0)
        obj.keyframe_insert(data_path="scale", frame=current_frame + 1)
        
        # Constant Interpolation
        if obj.animation_data and obj.animation_data.action:
            action = obj.animation_data.action
            if hasattr(action, "fcurves"):
                for fc in action.fcurves:
                    for kp in fc.keyframe_points:
                        kp.interpolation = 'CONSTANT'
    
    # Cleanup leere Nodes aus dem GLTF Import (Nodes/Empties)
    for o in bpy.context.selected_objects:
        if o.type != 'MESH':
            # Nur löschen, wenn es nicht unser geschützter Controller ist
            if not any(p.upper() in o.name.upper() for p in protected_keywords):
                bpy.data.objects.remove(o, do_unlink=True)

# 5. Final Scene Sync
bpy.context.scene.frame_start = 1
bpy.context.scene.frame_end = len(files)
bpy.context.scene.frame_set(1)
print(f"Sync complete. Master-Dummies preserved. {{len(files)}} frames processed.")
"""
    with open(script_path, "w") as f:
        f.write(blender_script)

#### Export Class for Blender (One):
class OneFileExportWorker(QThread): # One File
    export_finished = Signal(bool, str, str) # Variables: Success, script_name

    def __init__(self, data, path, obj_prefix, script_name, cpk, radii, def_rad, is_gpaw):
        super().__init__()
        self.data = data
        self.path = path
        self.obj_prefix = obj_prefix
        self.script_name = script_name
        self.cpk = cpk
        self.radii = radii
        self.def_rad = def_rad
        self.is_gpaw = is_gpaw
        self._abort = False

    def stop(self):
        self._abort = True

    def run(self):
        try:
            pl = pv.Plotter(off_screen=True)
            length = len(self.data.atom_points)
            
            for i in range(length):
                # === THE LIFESAVING LOOP CHECK ===
                # We check both our custom abort flag AND the native Qt interruption trigger.
                # If either is active, we stop immediately!
                if self._abort or self.isInterruptionRequested():
                    # Clean up the graphics context before leaving to prevent VTK memory deadlocks
                    pl.close()
                    self.export_finished.emit(False, self.path, "canceled")
                    return  # Stop the thread execution right here without emitting 'finished'
                
                pts = np.array(self.data.atom_points[i])
                types = self.data.atom_types[i]
                # generate mesh
                mesh = draw_mol_bld(pts, types, self.cpk, self.radii, self.def_rad, is_gpaw=self.is_gpaw)
                # Generate a unique name for the Blender script
                pl.add_mesh(mesh, name=f"{self.obj_prefix}_{i:03d}", scalars="RGB", rgb=True)
            
            pl.export_gltf(self.path)
            pl.close()
            self.export_finished.emit(True, self.path, f'{self.script_name}')
        except Exception as e:
            self.export_finished.emit(False, self.path, str(e))

def generate_blender_script_one(script_name):

    blender_script = f"""# created with MolVista by (C) 2026 Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for MolVista Blender Animation
# ==============================================================================
# A) Run This Script in Blender
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' use 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
# ==============================================================================
 
import bpy, re, os

# --- Helper: Natural Sort ---
def natural_key(text):
    return [int(c) if c.isdigit() else c.lower() for c in re.split('(\\\\d+)', text)]

# 1. Protection & Controller Setup
protected_keywords = ["Camera", "Plane", "Cylinder", "Sun", "World", "TRAJECTORY_CONTROL", "MASTER", "DUMMY"]

if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.collection.objects.link(cntrl)
    cntrl.empty_display_type = 'ARROWS'
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 2. THE DUMMY KILLER: Hide all template dummies from the start
for obj in bpy.data.objects:
    if "DUMMY" in obj.name.upper():
        obj.scale = (0, 0, 0)
        obj.hide_render = True

# 3. Collect and Sort all imported Meshes
all_meshes = [o for o in bpy.data.objects if o.type == 'MESH' and not any(p.upper() in o.name.upper() for p in protected_keywords)]
all_meshes.sort(key=lambda o: natural_key(o.name))

# 4. Master Material Link & Animation
master_mat = bpy.data.materials.get("MASTER_Molecule")

for i, obj in enumerate(all_meshes):
    target_frame = i + 1 
    
    # Parenting & Transform-Fix
    obj.parent = cntrl
    obj.matrix_parent_inverse = cntrl.matrix_world.inverted()
    
    if master_mat:
        obj.data.materials.clear()
        obj.data.materials.append(master_mat)

    # --- Animation (Visibility via Scale) ---
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=target_frame - 1)
    
    # Show Geometry
    obj.scale = (1, 1, 1) if len(obj.data.vertices) > 0 else (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=target_frame)
    
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=target_frame + 1)
    
    # Constant interpolation
    if obj.animation_data and obj.animation_data.action:
        act = obj.animation_data.action
        if hasattr(act, "fcurves"):
            for fc in act.fcurves:
                for kp in fc.keyframe_points:
                    kp.interpolation = 'CONSTANT'

# 5. Scene Finalize
if all_meshes:
    bpy.context.scene.frame_end = len(all_meshes)
    bpy.context.scene.frame_set(1)
    print(f"One-File Sync complete: {{len(all_meshes)}} Frames ready. Dummies hidden.")
"""
    with open(script_name, "w") as f:
        f.write(blender_script)

