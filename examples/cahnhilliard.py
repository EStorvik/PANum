from dolfinx import mesh
from dolfinx.mesh import Mesh

from mpi4py import MPI
import panum as pn

parameters = pn.ParametersCahnHilliard(T=2e-4, num_time_steps=20, nx=64, ny=64)

doublewell = pn.DoubleWellPolynomial()

diff_eq = pn.DifferentialEquationCahnHilliard(
    doublewell=doublewell, parameters=parameters
)

msh: Mesh = mesh.create_unit_square(
    MPI.COMM_WORLD,
    parameters.nx,
    parameters.ny,
    cell_type=mesh.CellType.triangle,
)

cross_initialcondition = pn.Cross(width=0.3)

femhandler = pn.FEMHandlerCahnHilliard(
    msh,
    parameters=parameters,
    initialcondition=cross_initialcondition,
    doublewell=doublewell,
)

callbacks = []
# Optional live plot of the phase field (requires pyvista/pyvistaqt).
plot_solution = True
if plot_solution:
    plot_callback = pn.PyvistaPlotCallback(
        femhandler, parameters, component=0, name="phi"
    )
    callbacks.append(plot_callback)

timediscretization = pn.ImplicitEuler(
    msh, parameters, femhandler, diff_eq, callbacks
)

timediscretization()
