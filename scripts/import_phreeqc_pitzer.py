"""Import the benchmark subset into a copy of the original PyPitzer SQLite snapshot."""

import argparse
from collections import defaultdict
from hashlib import sha256
import math
from pathlib import Path
import sqlite3


IONS = {"Na+", "K+", "Ca+2", "Mg+2", "Fe+2", "Cl-", "SO4-2"}
PHASES = {
    "Halite", "Sylvite", "Anhydrite", "Gypsum", "Arcanite", "Bischofite",
    "Thenardite", "Hexahydrite", "Epsomite", "Mirabilite", "Carnallite",
}
FIELDS = {"B0": "b0", "B1": "b1", "B2": "b2", "C0": "c_phi", "THETA": "theta"}
LOW, HIGH = 298.16, 473.16


def encode(values):
    return ",".join(format(value, ".17g") for value in values)


def extract(source):
    pairs = defaultdict(dict)
    triplets = {}
    reactions = {}
    section = phase = reaction = family = None
    for raw in source.splitlines():
        line = raw.partition("#")[0].strip()
        if not line:
            continue
        if not raw[0].isspace() and line in {"PHASES", "PITZER", "EXCHANGE_MASTER_SPECIES"}:
            section = line
            continue
        if section == "PHASES":
            if not raw[0].isspace():
                phase, reaction = line, None
            elif phase in PHASES and "=" in line:
                reaction = line
            elif reaction and line.lower().startswith(("-analytic ", "-analytical_expression ")):
                values = [float(x) for x in line.split()[1:]]
                values.extend([0.0] * (6 - len(values)))
                lhs, rhs = (part.strip() for part in reaction.split("="))
                products = [
                    term + ("(l)" if term.endswith("H2O") else "(aq)")
                    for term in rhs.split(" + ")
                ]
                solid = lhs.replace(":", "-")
                if phase == "Carnallite":
                    solid = "KCl-MgCl2-6H2O"
                equation = solid + "(s) = " + " + ".join(products)
                # PHREEQC's analytic expression returns log10(K).
                reactions[equation] = encode(
                    value if index == 3 else value * math.log(10)
                    for index, value in enumerate(values)
                )
        elif section == "PITZER":
            if line.startswith("-"):
                family = line[1:].split()[0].upper()
                continue
            if family not in FIELDS and family != "PSI":
                continue
            width = 3 if family == "PSI" else 2
            tokens = line.split()
            species = tokens[:width]
            if len(species) != width or not set(species) <= IONS:
                continue
            values = [float(x) for x in tokens[width:]]
            values.extend([0.0] * (6 - len(values)))
            key = ",".join(sorted(species))
            if family == "PSI":
                triplets[key] = encode(values)
            else:
                pairs[key][FIELDS[family]] = encode(values)
    return pairs, triplets, reactions


def install(database, source):
    raw = source.read_bytes()
    reference = f"USGS PHREEQC pitzer.dat (sha256:{sha256(raw).hexdigest()})"
    pairs, triplets, reactions = extract(raw.decode("utf-8"))
    if not pairs or not triplets or not reactions:
        raise ValueError("Expected Pitzer interactions and analytical phase equilibria")
    with sqlite3.connect(database) as db:
        for table, key_field, records in (
            ("binary_params", "pair", pairs),
            ("ternary_params", "triplet", {key: {"psi": value} for key, value in triplets.items()}),
        ):
            for key, fields in sorted(records.items()):
                db.execute(f"DELETE FROM {table} WHERE {key_field} = ? AND T_min >= ?", (key, LOW))
                columns = ", ".join(fields)
                placeholders = ", ".join("?" for _ in fields)
                db.execute(
                    f"INSERT INTO {table} ({key_field}, ref, T_min, T_max, eq_num, {columns}) "
                    f"VALUES (?, ?, ?, ?, 7, {placeholders})",
                    (key, reference, LOW, HIGH, *fields.values()),
                )
        for equation, values in sorted(reactions.items()):
            lhs, rhs = equation.split(" = ")
            # Match the solid formula regardless of product order.
            db.execute("DELETE FROM reaction WHERE reaction LIKE ? AND T_min >= ?", (lhs + " = %", LOW))
            db.execute(
                "INSERT INTO reaction (reaction_id, reaction, solubility, T_min, T_max, "
                "analytic, eq_num, ref, lhs, rhs) VALUES (?, ?, 1, ?, ?, ?, 6, ?, ?, ?)",
                (sha256(equation.encode()).hexdigest(), equation, LOW, HIGH, values, reference, lhs, rhs),
            )
    print(f"Imported {len(pairs)} pair, {len(triplets)} triplet, and {len(reactions)} phase records")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("pitzer_dat", type=Path)
    args = parser.parse_args()
    install(args.database, args.pitzer_dat)
