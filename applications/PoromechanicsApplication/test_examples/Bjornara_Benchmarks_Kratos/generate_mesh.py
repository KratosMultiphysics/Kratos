import numpy as np

def generate_bjornara_mdpa(filename="Bjornara.mdpa", Lx=200.0, Ly=1.0, Nx=400, Ny=1):
    dx = Lx / Nx
    dy = Ly / Ny

    # Nodes
    nodes = []
    node_map = {}
    node_id = 1
    for j in range(Ny + 1):
        for i in range(Nx + 1):
            x = i * dx
            y = j * dy
            nodes.append((node_id, x, y, 0.0))
            node_map[(i, j)] = node_id
            node_id += 1

    # Elements
    elements = []
    elem_id = 1
    for j in range(Ny):
        for i in range(Nx):
            n1 = node_map[(i, j)]
            n2 = node_map[(i + 1, j)]
            n3 = node_map[(i + 1, j + 1)]
            n4 = node_map[(i, j + 1)]
            elements.append((elem_id, n1, n2, n3, n4))
            elem_id += 1

    # Inflow boundary conditions at x = 0 (line conditions from top to bottom)
    conditions = []
    cond_id = 1
    inflow_nodes = set()
    for j in range(Ny):
        # from (0, (j+1)*dy) to (0, j*dy)
        top_node = node_map[(0, j + 1)]
        bot_node = node_map[(0, j)]
        conditions.append((cond_id, top_node, bot_node))
        inflow_nodes.add(top_node)
        inflow_nodes.add(bot_node)
        cond_id += 1

    # Outlet nodes at x = Lx
    outlet_nodes = []
    for j in range(Ny + 1):
        outlet_nodes.append(node_map[(Nx, j)])

    all_nodes = [n[0] for n in nodes]
    all_elems = [e[0] for e in elements]

    with open(filename, "w") as f:
        f.write("Begin ModelPartData\nEnd ModelPartData\n\n")
        f.write("Begin Properties 0\nEnd Properties\n\n")
        f.write("Begin Properties 1\n")
        f.write("  CONSTITUTIVE_LAW_NAME LinearElasticPlaneStrainSolid2DLaw\n")
        f.write("  SATURATION_LAW_NAME VanGenuchtenLaw\n")
        f.write("  YOUNG_MODULUS 3.0e7\n")
        f.write("  POISSON_RATIO 0.2\n")
        f.write("  DENSITY_SOLID 2.0e3\n")
        f.write("  DENSITY_LIQUID 1.0e3\n")
        f.write("  DENSITY_GAS 0.832e3\n")
        f.write("  POROSITY 0.2\n")
        f.write("  BULK_MODULUS_SOLID 1.0e25\n")
        f.write("  BULK_MODULUS_LIQUID 1.0e25\n")
        f.write("  BULK_MODULUS_GAS 1.0e25\n")
        f.write("  PERMEABILITY_XX 1.0e-10\n")
        f.write("  PERMEABILITY_YY 1.0e-10\n")
        f.write("  PERMEABILITY_ZZ 1.0e-10\n")
        f.write("  PERMEABILITY_XY 0.0\n")
        f.write("  PERMEABILITY_YZ 0.0\n")
        f.write("  PERMEABILITY_ZX 0.0\n")
        f.write("  DYNAMIC_VISCOSITY_LIQUID 1.0e-3\n")
        f.write("  DYNAMIC_VISCOSITY_GAS 2.0e-2\n")
        f.write("  BIOT_COEFFICIENT 0.6\n")
        f.write("  RESIDUAL_LIQUID_SATURATION 1.0e-4\n")
        f.write("  RESIDUAL_GAS_SATURATION 1.0e-4\n")
        f.write("  PORE_SIZE_FACTOR 0.6666666666666666\n")
        f.write("  GAS_ENTRY_PRESSURE 1.0e4\n")
        f.write("  MINIMUM_RELATIVE_PERMEABILITY 1.0e-4\n")
        f.write("  GAS_HENRY_SOLUBILITY_COEFF 0.0\n")
        f.write("  GAS_MOLAR_WEIGHT 44.01e-3\n")
        f.write("  TEMPERATURE 298.0\n")
        f.write("  TORTUOSITY_COEFF 1.0\n")
        f.write("  GAS_DIFFUSION_COEFF 2.0e-9\n")
        f.write("  LIQUID_DENSITY_REF_PRESSURE 1.0e3\n")
        f.write("  THICKNESS 1.0\n")
        f.write("End Properties\n\n")

        f.write("Begin Nodes\n")
        for nid, x, y, z in nodes:
            f.write(f"  {nid} {x:.6f} {y:.6f} {z:.6f}\n")
        f.write("End Nodes\n\n")

        f.write("Begin Elements UPlPgSmallStrainElement2D4N\n")
        for eid, n1, n2, n3, n4 in elements:
            f.write(f"  {eid} 1 {n1} {n2} {n3} {n4}\n")
        f.write("End Elements\n\n")

        f.write("Begin Conditions UPlPgNormalLiquidFluxCondition2D2N\n")
        for cid, n_top, n_bot in conditions:
            f.write(f"  {cid} 1 {n_top} {n_bot}\n")
        f.write("End Conditions\n\n")

        # SubModelParts
        f.write("Begin SubModelPart Material\n")
        f.write("  Begin SubModelPartNodes\n")
        for nid in all_nodes:
            f.write(f"    {nid}\n")
        f.write("  End SubModelPartNodes\n")
        f.write("  Begin SubModelPartElements\n")
        for eid in all_elems:
            f.write(f"    {eid}\n")
        f.write("  End SubModelPartElements\n")
        f.write("  Begin SubModelPartConditions\n")
        f.write("  End SubModelPartConditions\n")
        f.write("End SubModelPart\n\n")

        f.write("Begin SubModelPart NoDisp\n")
        f.write("  Begin SubModelPartNodes\n")
        for nid in all_nodes:
            f.write(f"    {nid}\n")
        f.write("  End SubModelPartNodes\n")
        f.write("  Begin SubModelPartElements\n")
        f.write("  End SubModelPartElements\n")
        f.write("  Begin SubModelPartConditions\n")
        f.write("  End SubModelPartConditions\n")
        f.write("End SubModelPart\n\n")

        f.write("Begin SubModelPart Pl_BC\n")
        f.write("  Begin SubModelPartNodes\n")
        for nid in outlet_nodes:
            f.write(f"    {nid}\n")
        f.write("  End SubModelPartNodes\n")
        f.write("  Begin SubModelPartElements\n")
        f.write("  End SubModelPartElements\n")
        f.write("  Begin SubModelPartConditions\n")
        f.write("  End SubModelPartConditions\n")
        f.write("End SubModelPart\n\n")

        f.write("Begin SubModelPart Pg_BC\n")
        f.write("  Begin SubModelPartNodes\n")
        for nid in outlet_nodes:
            f.write(f"    {nid}\n")
        f.write("  End SubModelPartNodes\n")
        f.write("  Begin SubModelPartElements\n")
        f.write("  End SubModelPartElements\n")
        f.write("  Begin SubModelPartConditions\n")
        f.write("  End SubModelPartConditions\n")
        f.write("End SubModelPart\n\n")

        f.write("Begin SubModelPart Normal_Liquid_Flux-auto-1\n")
        f.write("  Begin SubModelPartNodes\n")
        for nid in sorted(inflow_nodes):
            f.write(f"    {nid}\n")
        f.write("  End SubModelPartNodes\n")
        f.write("  Begin SubModelPartElements\n")
        f.write("  End SubModelPartElements\n")
        f.write("  Begin SubModelPartConditions\n")
        for cid, _, _ in conditions:
            f.write(f"    {cid}\n")
        f.write("  End SubModelPartConditions\n")
        f.write("End SubModelPart\n")

    print(f"Generated {filename} successfully with Nx={Nx}, Ny={Ny} (dx={dx}m).")

if __name__ == "__main__":
    generate_bjornara_mdpa()
