# =============================================================================
# create_merit_sqlite_indexes.py
#
# Purpose:
#   Create normal SQLite attribute indexes once for all delineator MERIT
#   vector databases.
#
# Why:
#   The RTree spatial indexes already exist and work. The slow part was normal
#   attribute lookup, especially l0_basins.nextdown and l0_basins.comid.
#
#   The nextdown index also holds comid (data version v4). The recursive
#   upstream query (queries.get_upstream_comids) reads only those two columns,
#   so SQLite can answer it from the index alone. With an index on nextdown
#   only, every step read the table row as well, about one 4 KB page per
#   upstream unit catchment: some 850 MB above the Amazon's mouth.
# =============================================================================

from pathlib import Path
import sqlite3
import time


VECTOR_DIR = Path(
    r"C:\Users\mheberger\Documents\watershed_app\static\data"
)


def table_exists(conn, table):
    row = conn.execute(
        """
        SELECT name
        FROM sqlite_master
        WHERE type = 'table'
          AND name = ?
        """,
        (table,),
    ).fetchone()

    return row is not None


def create_index(conn, table, column, index_name):
    if not table_exists(conn, table):
        print(f"    skip: table missing {table}")
        return

    t0 = time.perf_counter()

    conn.execute(
        f"CREATE INDEX IF NOT EXISTS {index_name} ON {table}({column})"
    )
    conn.commit()

    print(f"    {index_name:<45} {time.perf_counter() - t0:>8.2f} s")


def replace_index(conn, table, columns, index_name, old_index_name):
    """Drop old_index_name and create index_name in one transaction."""
    if not table_exists(conn, table):
        print(f"    skip: table missing {table}")
        return

    t0 = time.perf_counter()

    # Dropping first lets the new index reuse the old one's pages
    conn.execute("BEGIN")
    conn.execute(f"DROP INDEX IF EXISTS {old_index_name}")
    conn.execute(
        f"CREATE INDEX IF NOT EXISTS {index_name} ON {table}({columns})"
    )
    conn.commit()

    print(f"    {index_name:<45} {time.perf_counter() - t0:>8.2f} s")


def index_basins_db(db_file):
    print("")
    print("=" * 90)
    print(f"Basins DB: {db_file}")
    print("=" * 90)

    conn = sqlite3.connect(db_file)

    try:
        conn.execute("PRAGMA temp_store = MEMORY")
        conn.execute("PRAGMA cache_size = -200000")
        conn.execute("PRAGMA automatic_index = ON")

        create_index(
            conn,
            "l0_basins",
            "comid",
            "idx_l0_basins_comid_attr",
        )

        # Covering index for the upstream query (see the header). It replaces
        # the index on nextdown alone, which it makes redundant.
        replace_index(
            conn,
            "l0_basins",
            "nextdown, comid",
            "idx_l0_basins_nextdown_comid_attr",
            old_index_name="idx_l0_basins_nextdown_attr",
        )

        create_index(
            conn,
            "catchment_hierarchy",
            "l0_id",
            "idx_catchment_hierarchy_l0_id_attr",
        )

        create_index(
            conn,
            "expected_counts",
            "parent_id",
            "idx_expected_counts_parent_id_attr",
        )

    finally:
        conn.close()


def index_rivers_db(db_file):
    print("")
    print("=" * 90)
    print(f"Rivers DB: {db_file}")
    print("=" * 90)

    conn = sqlite3.connect(db_file)

    try:
        conn.execute("PRAGMA temp_store = MEMORY")
        conn.execute("PRAGMA cache_size = -200000")
        conn.execute("PRAGMA automatic_index = ON")

        create_index(
            conn,
            "rivers",
            "comid",
            "idx_rivers_comid_attr",
        )

    finally:
        conn.close()


def main():
    if not VECTOR_DIR.exists():
        raise FileNotFoundError(VECTOR_DIR)

    basins_files = sorted(VECTOR_DIR.glob("basins*.db"))
    rivers_files = sorted(VECTOR_DIR.glob("rivers*.db"))

    print(f"Vector dir: {VECTOR_DIR}")
    print(f"Basins DB files: {len(basins_files)}")
    print(f"Rivers DB files: {len(rivers_files)}")

    t_all = time.perf_counter()

    for db_file in basins_files:
        index_basins_db(db_file)

    for db_file in rivers_files:
        index_rivers_db(db_file)

    print("")
    print("=" * 90)
    print(f"Indexing complete in {time.perf_counter() - t_all:.2f} s")
    print("=" * 90)


if __name__ == "__main__":
    main()
