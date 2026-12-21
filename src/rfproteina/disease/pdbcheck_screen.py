"""Run pdbcheck's native inter-chain contact algorithm on saved mmCIF models."""

from __future__ import annotations

import hashlib
import math
from collections import Counter, defaultdict
from importlib import metadata
from pathlib import Path
from typing import TYPE_CHECKING

from rfproteina.disease import molprobity_inputs
from rfproteina.disease.corpus_provenance import declare

if TYPE_CHECKING:
    import gemmi
    from pdbcheck import Atom, Structure

METHOD_ID = "pdbcheck"
METHOD = "pdbcheck_0_1_0_interchain_heavy_atom"
MODEL_SCOPE = "whole_model_interchain"
VERSION = "0.1.0"
MAX_MODELS = molprobity_inputs.MAX_MODELS
MAX_ATOMS = 100_000
# The native implementation materializes all pairs within 3 Å. Count them
# first, to keep malformed overlapping models from exhausting process memory.
MAX_LOCAL_PAIRS = 2_000_000
PROVIDER = {"package": "pdbcheck", "version": VERSION, "api": "find_clashes", "input": "mmcif_native_atom_adapter"}
PDBCHECK_BARS = {"steric_max": 0, "tight_max": 0}
SEVERITIES = ("steric", "tight", "polar", "carbon")
_ID_FIELDS = ("asym_id", "seq_id", "comp_id", "atom_id")
BLOCKERS = frozenset({
    *(name.replace("molprobity_", "pdbcheck_") for name in molprobity_inputs.BLOCKERS),
    "pdbcheck_runtime_unavailable", "pdbcheck_provider_failure", "pdbcheck_unsupported_model",
    "pdbcheck_no_eligible_contacts", "pdbcheck_no_measurements", "pdbcheck_pair_limit",
})


class InputError(ValueError):
    """An exact model could not be represented by the native contact algorithm."""


def asset_available() -> bool:
    try:
        import pdbcheck

        return metadata.version("pdbcheck") == VERSION and pdbcheck.__version__ == VERSION
    except (ImportError, OSError, ValueError, RuntimeError, metadata.PackageNotFoundError):
        return False


def _records(block: gemmi.cif.Block, category: str) -> list[dict]:
    values = block.get_mmcif_category(category)
    fields = tuple(name.casefold() for name in values)
    return [dict(zip(fields, row, strict=True)) for row in zip(*values.values(), strict=True)] if values else []


def _value(row: dict, name: str) -> str:
    value = row.get(name.casefold())
    return value if isinstance(value, str) and value not in {".", "?"} else ""


def _identity(row: dict, field: str) -> str:
    return _value(row, "auth_" + field) or _value(row, "label_" + field)


def _resolve_chain_aliases(sites: list[dict]) -> None:
    """Resolve missing author names consistently for each original label chain."""
    aliases = defaultdict(set)
    author_names = set()
    for site in sites:
        label, auth = (_value(site, name) for name in ("label_asym_id", "auth_asym_id"))
        if auth:
            author_names.add(auth)
        if label and auth:
            aliases[label].add(auth)
    if any(len(names) > 1 for names in aliases.values()):
        raise InputError("pdbcheck_unsupported_model")
    for site in sites:
        label = _value(site, "label_asym_id")
        if not _value(site, "auth_asym_id"):
            if label in aliases:
                site["auth_asym_id"] = next(iter(aliases[label]))
            elif label in author_names:
                # A label-only name coincides with another author chain. The
                # original file does not say whether those chains are the same.
                raise InputError("pdbcheck_unsupported_model")


def _connection_partner(conn: dict, part: str, by_chain: dict, sites: list[dict], atoms: dict) -> Atom | None:
    """Resolve declared covalent endpoints against original label/auth IDs."""
    query = {name: _value(conn, f"{part}_{name}") for name in (
        f"{prefix}_{field}" for prefix in ("label", "auth") for field in _ID_FIELDS
    )}
    query = {name: value for name, value in query.items() if value}
    chain = next((name for name in ("label_asym_id", "auth_asym_id") if name in query), None)
    if chain is None or not any(name.endswith("atom_id") for name in query):
        raise InputError("pdbcheck_structure_invalid")
    insertion = _value(conn, f"pdbx_{part}_PDB_ins_code")
    alt = _value(conn, f"pdbx_{part}_label_alt_id")
    matches = []
    for index in by_chain.get((chain, query[chain]), ()):
        site = sites[index]
        if any(
            (_identity(site, name.removeprefix("auth_")) if name.startswith("auth_") else _value(site, name)) != value
            for name, value in query.items()
        ):
            continue
        if insertion and _value(site, "pdbx_PDB_ins_code") != insertion:
            continue
        if alt and _value(site, "label_alt_id") != alt:
            continue
        matches.append(index)
    if not matches:
        raise InputError("pdbcheck_unsupported_model")
    retained = [atoms[index] for index in matches if index in atoms]
    if len(retained) > 1:
        raise InputError("pdbcheck_unsupported_model")
    return retained[0] if retained else None


def _atom_key(atom: Atom) -> tuple[str, str, str]:
    return atom.chain, atom.resi, atom.name


def _structure(raw: bytes) -> Structure:
    """Adapt coordinates without writing a PDB or rounding any coordinates."""
    import gemmi
    from pdbcheck import Atom, Structure
    from pdbcheck.parser import SOLVENT

    block = gemmi.cif.read_string(raw.decode("utf-8")).sole_block()
    sites = _records(block, "_atom_site.")
    if not sites:
        raise InputError("pdbcheck_structure_invalid")
    if len(sites) > MAX_ATOMS:
        raise InputError("pdbcheck_input_over_limit")
    if len({_value(site, "pdbx_PDB_model_num") or "1" for site in sites}) != 1:
        raise InputError("pdbcheck_unsupported_model")
    _resolve_chain_aliases(sites)

    atoms = {}
    keys = set()
    residue_keys = {}
    by_chain = defaultdict(list)
    for index, site in enumerate(sites):
        by_chain["label_asym_id", _value(site, "label_asym_id")].append(index)
        by_chain["auth_asym_id", _identity(site, "asym_id")].append(index)
        alt = _value(site, "label_alt_id")
        residue = _identity(site, "comp_id")
        element = _value(site, "type_symbol").upper()
        occupancy = float(_value(site, "occupancy") or "1")
        if not math.isfinite(occupancy) or not 0 <= occupancy <= 1:
            raise InputError("pdbcheck_structure_invalid")
        if alt not in {"", "A"} or residue in SOLVENT or element == "H" or occupancy == 0:
            continue
        # Published classification covers C and the polar elements N/O/S.
        # Other chemistry (including metal coordination) has no native scale.
        if element not in {"C", "N", "O", "S"}:
            raise InputError("pdbcheck_unsupported_model")
        chain, number, name = (_identity(site, field) for field in ("asym_id", "seq_id", "atom_id"))
        insertion = _value(site, "pdbx_PDB_ins_code")
        position = number + insertion
        coord = tuple(float(_value(site, f"Cartn_{axis}")) for axis in "xyz")
        if not all((chain, number, residue, name)) or not all(map(math.isfinite, coord)):
            raise InputError("pdbcheck_structure_invalid")
        # Native link and SSBOND lookups use author chain and concatenated residue
        # identifiers. Distinct source residues must not collapse into one key.
        source_residue = (number, insertion, residue, _value(site, "label_asym_id"), _value(site, "label_seq_id"))
        if residue_keys.setdefault((chain, position), source_residue) != source_residue:
            raise InputError("pdbcheck_unsupported_model")
        atom = Atom(chain, position, residue, name, element, *coord)
        key = _atom_key(atom)
        if key in keys:
            raise InputError("pdbcheck_unsupported_model")
        keys.add(key)
        atoms[index] = atom

    links, ssbonds = set(), set()
    for conn in _records(block, "_struct_conn."):
        kind = _value(conn, "conn_type_id").casefold()
        if not (kind.startswith("covale") or kind in {"disulf", "modres"}):
            continue
        if any(_value(conn, f"ptnr{i}_symmetry") not in {"", "1_555"} for i in (1, 2)):
            raise InputError("pdbcheck_unsupported_model")
        a, b = (_connection_partner(conn, part, by_chain, sites, atoms) for part in ("ptnr1", "ptnr2"))
        if a is None or b is None or a.chain == b.chain:
            continue
        links.add((_atom_key(a), _atom_key(b)))
        if kind == "disulf":
            ssbonds.add(((a.chain, a.resi), (b.chain, b.resi)))
    return Structure(list(atoms.values()), frozenset(links), frozenset(ssbonds))


def _has_eligible_pair(structure: Structure) -> bool:
    from pdbcheck.clash import is_bonded

    chains = defaultdict(list)
    for atom in structure.atoms:
        chains[atom.chain].append(atom)
    groups = list(chains.values())
    examined = 0
    for index, first in enumerate(groups):
        for second in groups[index + 1:]:
            for a in first:
                for b in second:
                    examined += 1
                    if examined > MAX_LOCAL_PAIRS:
                        raise InputError("pdbcheck_pair_limit")
                    distance = math.dist((a.x, a.y, a.z), (b.x, b.y, b.z))
                    if not is_bonded(a, b, structure.links, structure.ssbonds, distance):
                        return True
    return False


def validate_measurement(raw: object) -> dict:
    if not isinstance(raw, dict):
        return {}
    fields = (*SEVERITIES, "eligible_atoms", "eligible_chains")
    result = {field: raw.get(field) for field in fields}
    if any(type(value) is not int or value < 0 for value in result.values()):
        return {}
    atoms, chains = result["eligible_atoms"], result["eligible_chains"]
    if not 2 <= chains <= atoms <= MAX_ATOMS:
        return {}
    # An even chain distribution gives the maximum number of inter-chain pairs.
    quotient, remainder = divmod(atoms, chains)
    max_pairs = (atoms * atoms - (chains - remainder) * quotient**2 - remainder * (quotient + 1)**2) // 2
    if sum(result[key] for key in SEVERITIES) > min(MAX_LOCAL_PAIRS, max_pairs):
        return {}
    return result


def measure(raw: bytes) -> dict:
    """Return only native contact-category counts and explicit input coverage."""
    from pdbcheck import find_clashes
    from pdbcheck.clash import CARBON
    from scipy.spatial import cKDTree

    try:
        structure = _structure(raw)
    except InputError:
        raise
    except (ValueError, RuntimeError, TypeError, UnicodeError, IndexError, KeyError, OverflowError) as exc:
        raise InputError("pdbcheck_structure_invalid") from exc
    atoms = structure.atoms
    chains = len({atom.chain for atom in atoms})
    if chains < 2:
        raise InputError("pdbcheck_no_eligible_contacts")
    tree = cKDTree([(atom.x, atom.y, atom.z) for atom in atoms])
    pair_count = (tree.count_neighbors(tree, CARBON) - len(atoms)) // 2
    if pair_count > MAX_LOCAL_PAIRS:
        raise InputError("pdbcheck_pair_limit")
    if not _has_eligible_pair(structure):
        raise InputError("pdbcheck_no_eligible_contacts")
    counts = Counter(contact.severity for contact in find_clashes(structure))
    if set(counts) - set(SEVERITIES):
        raise InputError("pdbcheck_provider_failure")
    values = {key: counts[key] for key in SEVERITIES}
    return {**values, "eligible_atoms": len(atoms), "eligible_chains": chains}


def screen_run(directory: Path, *, candidate: str | None = None, candidate_key: str | None = None) -> dict:
    run = {
        "method": METHOD, "model_scope": MODEL_SCOPE, "scope": "run" if candidate is None else "candidate",
        "status": "untested", "attempted": 0, "reported": 0, "complete": 0, "samples": [],
        "corpus_provenance": declare(METHOD),
    }
    inputs, blocker = molprobity_inputs.resolve_inputs(directory, candidate, candidate_key=candidate_key)
    if blocker:
        return {**run, "blocker": blocker.replace("molprobity_", "pdbcheck_")}
    if candidate is not None and any(not model.candidate_id for model in inputs):
        return {**run, "blocker": "pdbcheck_candidate_ambiguous"}
    available = asset_available()
    samples = run["samples"]
    reported = 0
    for model in inputs:
        row = {"candidate_id": model.candidate_id, "status": "untested"}
        samples.append(row)
        if model.blocker or model.path is None:
            row["blocker"] = (model.blocker or "molprobity_structure_unreadable").replace("molprobity_", "pdbcheck_")
            continue
        if not available:
            row["blocker"] = "pdbcheck_runtime_unavailable"
            continue
        try:
            raw = molprobity_inputs.read_structure(model.path)
            row["input_sha256"] = hashlib.sha256(raw).hexdigest()
            values = validate_measurement(measure(raw))
            if not values:
                raise InputError("pdbcheck_provider_failure")
        except molprobity_inputs.MolProbityInputError as exc:
            row["blocker"] = str(exc).replace("molprobity_", "pdbcheck_")
        except InputError as exc:
            row["blocker"] = str(exc)
        except (ImportError, OSError, ValueError, RuntimeError, TypeError, IndexError, OverflowError):
            row["blocker"] = "pdbcheck_provider_failure"
        else:
            row.update(status="reported", **values)
            reported += 1
    run.update(attempted=len(samples), reported=reported, complete=reported)
    if reported:
        run.update(status="reported" if reported == len(samples) else "partial", provider=PROVIDER.copy())
    else:
        run["blocker"] = "pdbcheck_no_measurements"
    return run
