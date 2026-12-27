"""Draw an interactive Frustratogram from VMD's embedded Python interpreter."""

import traceback

import numpy as np
import numba
import MDAnalysis as mda
from frustratometer import AWSEM, SparseMatrix, Structure
from vmd import atomsel, graphics, molecule, vmdcallbacks, vmdnumpy


def validate_structure(pdb_filename):
    universe = mda.Universe(pdb_filename)
    chains = []
    resids = []
    chain_breaks = []
    residue_index = -1

    for segment in universe.segments:
        if not segment.segid:
            raise ValueError("Empty chain names are not supported.")
        chains.append(segment.segid)
        chain_resids = []
        for residue in segment.residues:
            try:
                resid = int(residue.resid)
                if residue.resid != resid:
                    raise ValueError
            except (TypeError, ValueError):
                raise ValueError("Cannot parse residue ID {!r}.".format(residue.resid))
            residue_index += 1
            chain_resids.append(resid)

        if len(chain_resids) < 2:
            raise ValueError("Each chain must contain at least two residues.")
        if any(right - left != 1 for left, right in zip(chain_resids, chain_resids[1:])):
            raise ValueError(
                "Non-contiguous residue IDs in chain {}: {}".format(
                    segment.segid, chain_resids
                )
            )
        resids.extend(chain_resids)
        chain_breaks.append(residue_index + 1)

    return chains, resids, chain_breaks[:-1]


@numba.njit(parallel=False)
def get_sparse_contacts(coords, cutoff=40.0, minimum_sequence_separation=1):
    rows = []
    cols = []
    data = []
    for i in range(coords.shape[0]):
        for j in range(i + minimum_sequence_separation, coords.shape[0]):
            delta = coords[i] - coords[j]
            distance = float(np.sqrt(np.dot(delta, delta)))
            if distance <= cutoff:
                rows.extend((i, j))
                cols.extend((j, i))
                data.extend((distance, distance))
    return np.asarray(rows), np.asarray(cols), np.asarray(data)


def get_contact_records(rows, cols, distances, frustration_indices, sigma_wats,
                        chains, resids, chain_breaks):
    starts = [0] + chain_breaks
    records = []
    for residue1, residue2, distance, frustration, sigma_wat in zip(
        rows, cols, distances, frustration_indices, sigma_wats
    ):
        if distance < 3.5:
            continue
        if distance <= 6.5:
            style = "short"
        elif distance <= 9.5:
            style = "water-mediated" if sigma_wat >= 0.5 else "long"
        else:
            continue

        if frustration > 0.78:
            descriptor = "minimally"
        elif frustration < -1.0:
            descriptor = "highly"
        else:
            continue

        chain1 = next(
            (chains[i] for i in range(len(starts) - 1)
             if starts[i] <= residue1 < starts[i + 1]),
            chains[-1],
        )
        chain2 = next(
            (chains[i] for i in range(len(starts) - 1)
             if starts[i] <= residue2 < starts[i + 1]),
            chains[-1],
        )
        records.append(
            (resids[residue1], resids[residue2], chain1, chain2, style, descriptor)
        )
    return records


def _prompt_for_sequence(error):
    try:
        from tkinter import simpledialog
    except ImportError as exc:
        raise RuntimeError(
            "Could not infer the protein sequence from the structure. "
            "Use standard three-letter residue names or provide a compatible "
            "structure file."
        ) from exc

    sequence = simpledialog.askstring(
        "Frustratometer: Input Required",
        "Topology parser failed ({}). Enter the full amino-acid sequence "
        "in standard one-letter code:".format(error),
    )
    if not sequence:
        raise RuntimeError("A protein sequence is required to initialize AWSEM.")
    return sequence.strip()


class InteractiveFrustratometer:
    def __init__(self):
        self.molid = None
        self.calculator = None
        self.chains = []
        self.resids = []
        self.chain_breaks = []
        self.physics_mask = None
        self.visual_mask = None
        self.visual_residue_keys = []
        self.line_ids = []
        self.last_physics = None
        self.last_visual = None
        self.contact_records = []
        self.in_callback = False
        self.failed_molid = None

        for event in ("display_update", "frame", "timestep", "initialize_structure"):
            vmdcallbacks.add_callback(event, self._on_vmd_event, self)
        print("Interactive Frustratometer enabled.")
        self.update()

    def close(self):
        for event in ("display_update", "frame", "timestep", "initialize_structure"):
            vmdcallbacks.del_callback(event, self._on_vmd_event, self)
        self._clear_graphics()

    def _on_vmd_event(self, _userdata, _event_args):
        self.update()

    def _clear_graphics(self):
        if self.molid is not None and molecule.exists(self.molid):
            for graphic_id in self.line_ids:
                graphics.delete(self.molid, graphic_id)
        self.line_ids = []

    def _set_active_molecule(self, molid):
        self._clear_graphics()
        self.molid = molid
        self.calculator = None
        self.chains = []
        self.resids = []
        self.chain_breaks = []
        self.physics_mask = None
        self.visual_mask = None
        self.visual_residue_keys = []
        self.last_physics = None
        self.last_visual = None
        self.contact_records = []

        atom_count = molecule.numatoms(molid)
        self.physics_mask = np.asarray(
            vmdnumpy.atomselect(
                "name CB or (resname GLY IGL and name CA)", molid=molid
            ),
            dtype=bool,
        )
        self.visual_mask = np.asarray(
            vmdnumpy.atomselect("name CA", molid=molid), dtype=bool
        )
        if self.physics_mask.shape != (atom_count,) or self.visual_mask.shape != (
            atom_count,
        ):
            raise RuntimeError("VMD atom-selection masks do not match molecule topology.")

        visual_selection = atomsel.atomsel("name CA", molid=molid)
        try:
            chains = visual_selection.get("chain")
            resids = visual_selection.get("resid")
        finally:
            visual_selection.delete()
        self.visual_residue_keys = [
            (str(chain).strip(), int(resid)) for chain, resid in zip(chains, resids)
        ]
        if len(self.visual_residue_keys) != int(np.count_nonzero(self.visual_mask)):
            raise RuntimeError(
                "VMD CA selection metadata does not match its coordinate mask."
            )

        filenames = molecule.get_filenames(molid)
        if not filenames:
            raise RuntimeError("The top molecule has no structure file.")
        pdb_filename = filenames[0]
        self.chains, self.resids, self.chain_breaks = validate_structure(pdb_filename)

        try:
            structure = Structure(pdb_filename, repair_pdb=None, sparse=True)
            distances = structure.distance_matrix
            sequence = structure.sequence
        except Exception as error:
            sequence = _prompt_for_sequence(error)
            coords = self._read_coordinates()
            rows, cols, data = get_sparse_contacts(coords, cutoff=40.0)
            distances = SparseMatrix(rows, cols, data=data, shape=len(coords))

        self.calculator = AWSEM.from_distance_matrix(
            distances,
            sequence,
            chain_breaks=self.chain_breaks,
            full_pdb_distance_matrix=None,
            z_coords=None,
            expose_indicator_functions=False,
            sparse=True,
            fast=True,
            backend="numba",
            min_sequence_separation_contact=7,
            min_sequence_separation_electrostatics=7,
            min_sequence_separation_rho=2,
            minimum_sequence_separation=7,
            k_electrostatics=5 * 4.184,
        )
        print("Frustratometer initialized for molecule {}.".format(molid))

    def _read_coordinates(self, coordinates=None):
        if coordinates is None:
            coordinates = vmdnumpy.timestep(self.molid)
        if coordinates.shape != (len(self.physics_mask), 3):
            raise RuntimeError("VMD coordinate array does not match cached topology.")
        return coordinates[self.physics_mask]

    def _read_visual_coordinates(self, coordinates):
        return {
            residue_key: tuple(float(value) for value in coordinate)
            for residue_key, coordinate in zip(
                self.visual_residue_keys,
                coordinates[self.visual_mask],
            )
        }

    def _calculate(self, coordinates):
        calculator = self.calculator
        rows, cols, data = get_sparse_contacts(
            coordinates,
            cutoff=calculator.distance_cutoff_contact,
            minimum_sequence_separation=1,
        )
        distances = SparseMatrix(rows, cols, data=data, shape=len(coordinates))
        calculator.change_conformation(distances, distances, distances, distances)

        selected = [
            index for index, (row, col) in enumerate(zip(rows, cols))
            if abs(row - col) >= 7
        ]
        selected_rows = [rows[index] for index in selected]
        selected_cols = [cols[index] for index in selected]
        selected_distances = [data[index] for index in selected]
        frustration = calculator.configurational_frustration()[
            selected_rows, selected_cols
        ]
        if np.any(np.isnan(frustration)):
            raise ValueError("Frustration calculation produced NaN values.")

        rho1 = calculator.rho_r[selected_rows]
        rho2 = calculator.rho_r[selected_cols]
        sigma_wats = (
            0.25
            * (1 - np.tanh(calculator.eta_sigma * (rho1 - calculator.rho_0)))
            * (1 - np.tanh(calculator.eta_sigma * (rho2 - calculator.rho_0)))
        )
        return get_contact_records(
            selected_rows,
            selected_cols,
            selected_distances,
            frustration,
            sigma_wats,
            self.chains,
            self.resids,
            self.chain_breaks,
        )

    def _draw(self, visual_coordinates):
        self._clear_graphics()
        for resid1, resid2, chain1, chain2, style, descriptor in self.contact_records:
            start = visual_coordinates.get((str(chain1).strip(), int(resid1)))
            end = visual_coordinates.get((str(chain2).strip(), int(resid2)))
            if start is None or end is None:
                continue
            graphics.color(self.molid, "green" if descriptor == "minimally" else "red")
            graphic_id = graphics.line(
                self.molid,
                start,
                end,
                style="dashed" if style == "water-mediated" else "solid",
                width=2,
            )
            self.line_ids.append(graphic_id)

    def update(self):
        if self.in_callback:
            return
        self.in_callback = True
        top_molid = None
        try:
            top_molid = molecule.get_top()
            if top_molid < 0:
                if self.molid is not None:
                    self._clear_graphics()
                    self.molid = None
                    self.calculator = None
                    self.last_physics = None
                    self.last_visual = None
                    self.contact_records = []
                    self.physics_mask = None
                    self.visual_mask = None
                    self.visual_residue_keys = []
                self.failed_molid = None
                return
            if top_molid == self.failed_molid:
                return
            if top_molid != self.molid:
                self.failed_molid = None
                self._set_active_molecule(top_molid)

            coordinates = vmdnumpy.timestep(self.molid)
            physics = self._read_coordinates(coordinates)
            visual = self._read_visual_coordinates(coordinates)
            physics_signature = physics.tobytes()
            visual_signature = tuple(sorted(visual.items()))

            if physics_signature != self.last_physics:
                self.contact_records = self._calculate(physics)
                self.last_physics = physics_signature
                self.last_visual = None
            if visual_signature != self.last_visual:
                self._draw(visual)
                self.last_visual = visual_signature
        except Exception:
            traceback.print_exc()
            self.failed_molid = top_molid
        finally:
            self.in_callback = False


if "_INTERACTIVE_FRUSTRATOMETER" in globals():
    _INTERACTIVE_FRUSTRATOMETER.close()
_INTERACTIVE_FRUSTRATOMETER = InteractiveFrustratometer()
