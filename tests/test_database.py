import hashlib
import sqlite3

import pytest

from pypitzer._database import DATABASE_SHA256, ParameterRepository


def test_carnallite_legacy_phase_id_resolves_to_canonical_reaction():
    repository = ParameterRepository()
    for temperature_k in (298.16, 373.16):
        assert repository.phase_reaction(
            "KCl:MgCl2:6H2O", temperature_k
        ) == repository.phase_reaction("KCl-MgCl2-6H2O", temperature_k)


def test_all_legacy_hydrate_ids_resolve_to_canonical_reactions():
    repository = ParameterRepository()
    for phase in repository.phases():
        if ":" in phase.phase_id:
            temperature_k = phase.temperature_max_k
            assert repository.phase_reaction(
                phase.phase_id.replace(":", "-"), temperature_k
            ) == repository.phase_reaction(phase.phase_id, temperature_k)

    assert repository.phase_reaction("hydrohalite", 273.16) == repository.phase_reaction(
        "NaCl:2H2O", 273.16
    )


def test_database_snapshot_checksum_and_counts():
    repository = ParameterRepository()
    assert hashlib.sha256(repository.path.read_bytes()).hexdigest() == DATABASE_SHA256
    with repository._connect() as connection:
        counts = {
            table: connection.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
            for table in ("binary_params", "ternary_params", "reaction")
        }
    assert counts == {"binary_params": 107, "ternary_params": 139, "reaction": 79}


def test_database_connection_is_read_only():
    repository = ParameterRepository()
    with repository._connect() as connection:
        with pytest.raises(sqlite3.OperationalError):
            connection.execute("DELETE FROM binary_params")


def test_phase_lookup_resolves_internal_reaction():
    reaction = ParameterRepository().phase_reaction("sylvite", 298.15)
    assert reaction.equation == "KCl(s) = Cl-(aq) + K+(aq)"
    assert reaction.stoichiometry["KCl(s)"] == -1.0
    assert reaction.stoichiometry["K+(aq)"] == 1.0
