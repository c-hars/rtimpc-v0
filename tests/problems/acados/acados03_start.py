# Prints the target and start of acados03, using acados's own chain_mass example.
# Usage: python acados03_start.py <acados>/examples/acados_python/chain_mass
import sys
import numpy as np

sys.path.insert(0, sys.argv[1])
from export_chain_mass_integrator import export_chain_mass_integrator
from utils import compute_steady_state, get_chain_params

p = get_chain_params()
n_mass, m, D, L = (p[k] for k in ("n_mass", "m", "D", "L"))

end = np.array([[L * (n_mass - 1) * 6], [0], [0]])
rest = compute_steady_state(n_mass, m, D, L, np.zeros((3, 1)), end)

integrator = export_chain_mass_integrator(n_mass, m, D, L)
start = rest.flatten()
for i in range(5):
    start = integrator.simulate(x=start, u=p["u_init"])

np.set_printoptions(precision=10, suppress=True)
print("y_ref\n", rest.reshape(-1, 3))
print("x0\n", start.reshape(-1, 3))
