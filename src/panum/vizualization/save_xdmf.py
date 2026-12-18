from dolfinx.io import XDMFFile
from mpi4py import MPI
from dolfinx.mesh import Mesh

from pathlib import Path
from dolfinx.fem import Function
from panum import FEMHandler


class SaveXDMFCallback:
    def __init__(
        self,
        file_paths: dict[int, str],
        msh: Mesh,
        femhandler: FEMHandler,
        t0: float = 0,
    ):
        """
        arguments:
        - file_paths: a dictionary where the keys represent the
            component to be saved, and the values are the paths
            where it should be saved.
        """
        self.output_files: dict[int, XDMFFile] = {}
        # Collapsed (not split()) sub-functions, so vector components
        # (e.g. u = (ux, uy)) keep their own contiguous dof layout
        # instead of the shared mixed-space one, which XDMF output needs.
        self.output_functions: dict[int, Function] = {}
        self.sub_dofs: dict[int, "list[int]"] = {}
        for component, path in file_paths.items():
            path = Path(path)
            path.parent.mkdir(parents=True, exist_ok=True)

            collapsed_space, sub_dofs = femhandler.V.sub(component).collapse()
            u_out = Function(collapsed_space)
            u_out.x.array[:] = femhandler.xi.x.array[sub_dofs]
            u_out.x.scatter_forward()

            self.output_functions[component] = u_out
            self.sub_dofs[component] = sub_dofs

            self.output_files[component] = XDMFFile(MPI.COMM_WORLD, path, "w")
            self.output_files[component].write_mesh(msh)
            self.output_files[component].write_function(u_out, t0)

    def __call__(self, step: int, t: float, femhandler: FEMHandler):
        for component, file in self.output_files.items():
            u_out = self.output_functions[component]
            u_out.x.array[:] = femhandler.xi.x.array[self.sub_dofs[component]]
            u_out.x.scatter_forward()
            file.write_function(u_out, t)
