import json
import hashlib
import os
import numpy as np
import pandas as pd
import KratosMultiphysics as KM
import KratosMultiphysics.PoromechanicsApplication as KP
from run_bjornara import AdaptiveBjornaraAnalysis

setups = {
    1: {'K': 1.0e-10, 'Pb': 1.0e4, 'q': 1.0e-2, 'name': 'Setup 1 (Base Case)'},
    2: {'K': 1.0e-11, 'Pb': 1.0e4, 'q': 1.0e-2, 'name': 'Setup 2 (Low Permeability)'},
    3: {'K': 1.0e-10, 'Pb': 1.0e3, 'q': 1.0e-2, 'name': 'Setup 3 (Low Entry Pressure)'},
    4: {'K': 1.0e-10, 'Pb': 1.0e4, 'q': 1.0e-1, 'name': 'Setup 4 (High Influx Rate)'}
}

def md5(fname):
    with open(fname, 'rb') as f:
        return hashlib.md5(f.read()).hexdigest()

results_prop = []

print("================================================================================")
print("  CHECK 3: VERIFICATION OF INPUT PROPERTIES & COMPARISON OF SETUPS 2 AND 3")
print("================================================================================")

for sid in [1, 2, 3, 4]:
    sinfo = setups[sid]
    m = 2.0 / 3.0
    n = 3.0
    Sw0 = 0.05
    pc0 = sinfo['Pb'] * (Sw0**(-1.0 / m) - 1.0)**(1.0 / n)
    pg0 = 1.0e6
    pl0 = pg0 - pc0

    with open('PoroMaterials.json', 'r') as f:
        mat_data = json.load(f)
    var = mat_data['properties'][0]['Material']['Variables']
    var['PERMEABILITY_XX'] = sinfo['K']
    var['PERMEABILITY_YY'] = sinfo['K']
    var['PERMEABILITY_ZZ'] = sinfo['K']
    var['GAS_ENTRY_PRESSURE'] = sinfo['Pb']
    mat_filename = f'PoroMaterials_setup{sid}.json'
    with open(mat_filename, 'w') as f:
        json.dump(mat_data, f, indent=4)

    with open('ProjectParameters.json', 'r') as f:
        proj_data = json.load(f)
    proj_data['solver_settings']['material_import_settings']['materials_filename'] = mat_filename
    for p in proj_data['processes']['constraints_process_list']:
        if p['Parameters']['model_part_name'] == 'PorousModelPart.Pl_BC':
            p['Parameters']['value'] = pl0
        elif p['Parameters']['model_part_name'] == 'PorousModelPart.Pg_BC':
            p['Parameters']['value'] = pg0
    for p in proj_data['processes']['loads_process_list']:
        if p['Parameters']['model_part_name'] == 'PorousModelPart.Normal_Liquid_Flux-auto-1':
            p['Parameters']['value'] = sinfo['q']
    proj_data['problem_data']['end_time'] = 0.01
    param_filename = f'ProjectParameters_setup{sid}.json'
    with open(param_filename, 'w') as f:
        json.dump(proj_data, f, indent=4)

    model = KM.Model()
    with open(param_filename) as f:
        params = KM.Parameters(f.read())
    sim = AdaptiveBjornaraAnalysis(model, params, pg0, pl0, sinfo['q'])
    sim.Initialize()
    mp = sim._GetSolver().GetComputingModelPart()
    elem = list(mp.Elements)[0]
    prop = elem.Properties
    
    k_xx_var = KM.KratosGlobals.GetVariable('PERMEABILITY_XX')
    pb_var = KM.KratosGlobals.GetVariable('GAS_ENTRY_PRESSURE')
    pore_var = KM.KratosGlobals.GetVariable('PORE_SIZE_FACTOR')
    flux_var = KM.KratosGlobals.GetVariable('NORMAL_LIQUID_FLUX')

    k_xx = prop.GetValue(k_xx_var)
    pb = prop.GetValue(pb_var)
    pore_factor = prop.GetValue(pore_var)
    
    cond = list(mp.Conditions)[0]
    c_geom = cond.GetGeometry()
    q_flux = c_geom[0].GetSolutionStepValue(flux_var)

    mat_md5 = md5(mat_filename)
    param_md5 = md5(param_filename)

    results_prop.append({
        'Setup': sid,
        'Name': sinfo['name'],
        'PoroMaterials_MD5': mat_md5,
        'ProjectParameters_MD5': param_md5,
        'PERMEABILITY_XX': k_xx,
        'GAS_ENTRY_PRESSURE': pb,
        'PORE_SIZE_FACTOR': pore_factor,
        'NORMAL_LIQUID_FLUX': q_flux
    })

    print(f"\n--- SETUP {sid}: {sinfo['name']} ---")
    print(f"  PoroMaterials.json MD5:     {mat_md5}")
    print(f"  ProjectParameters.json MD5: {param_md5}")
    print(f"  Element PERMEABILITY_XX:    {k_xx:.2e} m2")
    print(f"  Element GAS_ENTRY_PRESSURE: {pb:.2e} Pa")
    print(f"  Element PORE_SIZE_FACTOR:   {pore_factor:.6f}")
    print(f"  Condition NORMAL_LIQUID_FLUX: {q_flux:.2e} m/s")

# Save results prop to CSV
df_prop = pd.DataFrame(results_prop)
df_prop.to_csv("check3_element_inputs_md5.csv", index=False)
print("\nSaved check3_element_inputs_md5.csv successfully.")

# Comparison of nodal results between Setup 2 and 3
df_all = pd.read_csv('kratos_bjornara_results.csv')
s2 = df_all[df_all['Setup'] == 2].sort_values('x')
s3 = df_all[df_all['Setup'] == 3].sort_values('x')

diff_Sw = np.abs(s2['Sw'].values - s3['Sw'].values)
diff_Pl = np.abs(s2['Pl'].values - s3['Pl'].values)
diff_Pg = np.abs(s2['Pg'].values - s3['Pg'].values)
diff_Pc = np.abs(s2['Pc'].values - s3['Pc'].values)

print("\n================================================================================")
print("  NODAL DIFFERENCE COMPARISON: SETUP 2 vs SETUP 3")
print("================================================================================")
print(f"  Max Absolute Difference |Sw_2 - Sw_3|: {np.max(diff_Sw):.6e}")
print(f"  Max Absolute Difference |Pl_2 - Pl_3|: {np.max(diff_Pl):.6e} Pa")
print(f"  Max Absolute Difference |Pg_2 - Pg_3|: {np.max(diff_Pg):.6e} Pa")
print(f"  Max Absolute Difference |Pc_2 - Pc_3|: {np.max(diff_Pc):.6e} Pa")
print(f"  Mean Ratio Pc_2 / Pc_3 (at x > 0):    {np.mean(s2['Pc'].values[1:] / s3['Pc'].values[1:]):.6f}")
print(f"  Capillary Diffusion Product K * Pb:")
print(f"    Setup 2: K * Pb = {setups[2]['K']:.1e} * {setups[2]['Pb']:.1e} = {setups[2]['K'] * setups[2]['Pb']:.2e} N")
print(f"    Setup 3: K * Pb = {setups[3]['K']:.1e} * {setups[3]['Pb']:.1e} = {setups[3]['K'] * setups[3]['Pb']:.2e} N")
print("================================================================================")

# Save comparison to CSV
df_s2_s3 = pd.DataFrame({
    'x': s2['x'].values,
    'Sw_Setup2': s2['Sw'].values,
    'Sw_Setup3': s3['Sw'].values,
    'diff_Sw': diff_Sw,
    'Pl_Setup2': s2['Pl'].values,
    'Pl_Setup3': s3['Pl'].values,
    'diff_Pl': diff_Pl,
    'Pg_Setup2': s2['Pg'].values,
    'Pg_Setup3': s3['Pg'].values,
    'diff_Pg': diff_Pg,
    'Pc_Setup2': s2['Pc'].values,
    'Pc_Setup3': s3['Pc'].values,
    'ratio_Pc2_Pc3': s2['Pc'].values / np.maximum(1e-12, s3['Pc'].values)
})
df_s2_s3.to_csv("check3_setup2_vs_setup3_nodal_comparison.csv", index=False)
print("Saved check3_setup2_vs_setup3_nodal_comparison.csv successfully.")
