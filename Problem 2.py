import numpy as np
from Polymer import macroMolecule, Position


def run_simulation():
    # 1. Get User Inputs
    target_n = input("degree of polymerization (1000)?: ")
    N = int(target_n) if target_n else 1000

    num_mols_in = input("How many molecules (50)?: ")
    num_mols = int(num_mols_in) if num_mols_in else 50

    # 2. Storage for metrics
    e2e_list = []
    rg_list = []
    cm_list = []
    n_actual_list = []

    # 3. Simulation Loop
    for _ in range(num_mols):
        # Calculate N from Normal Distribution: mean=N, std=0.1N
        n_val = int(np.random.normal(N, 0.1 * N))
        mol = macroMolecule(degreeOfPolymerization=max(1, n_val))

        # Store results (Converting m to μm for output)
        e2e_list.append(mol.getEndToEnd() * 1e6)
        rg_list.append(mol.getRadiusOfGyration() * 1e6)
        cm_list.append(mol.getCenterOfMass())
        n_actual_list.append(mol.N)

    # 4. Statistical Calculations
    # Avg Center of Mass (nm)
    avg_cm = Position(x=0, y=0, z=0)
    for p in cm_list:
        avg_cm += p
    avg_cm = (avg_cm / num_mols) * 1e9  # convert to nm

    # PDI = <N^2> / <N>^2
    pdi = np.mean(np.square(n_actual_list)) / (np.mean(n_actual_list) ** 2)

    # 5. Output
    print(f"\nMetrics for {num_mols} molecules of degree of polymerization = {N}")
    print(f"Avg. Center of Mass (nm) = {avg_cm.getStr(3)}")

    print("End-to-end distance (μm):")
    print(f"Average = {np.mean(e2e_list):.3f}")
    print(f"Std. Dev. = {np.std(e2e_list):.3f}")

    print("Radius of gyration (μm):")
    print(f"Average = {np.mean(rg_list)*1000:.3f}")
    print(f"Std. Dev. = {np.std(rg_list)*1000:.3f}")

    print(f"PDI = {pdi:.2f}")


if __name__ == "__main__":
    run_simulation()