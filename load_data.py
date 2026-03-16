from __future__ import annotations

import sqlite3
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / 'cell-count.csv'
DB_PATH = ROOT / 'cell_counts.db'

CELL_COLUMNS = ['b_cell', 'cd8_t_cell', 'cd4_t_cell', 'nk_cell', 'monocyte']

SCHEMA_SQL = '''
PRAGMA foreign_keys = ON;

DROP TABLE IF EXISTS cell_counts;
DROP TABLE IF EXISTS samples;
DROP TABLE IF EXISTS populations;
DROP TABLE IF EXISTS subjects;

CREATE TABLE subjects (
    subject_id TEXT PRIMARY KEY,
    project TEXT NOT NULL,
    condition TEXT NOT NULL,
    age INTEGER,
    sex TEXT,
    treatment TEXT,
    response TEXT
);

CREATE TABLE samples (
    sample_id TEXT PRIMARY KEY,
    subject_id TEXT NOT NULL,
    sample_type TEXT NOT NULL,
    time_from_treatment_start INTEGER NOT NULL,
    FOREIGN KEY (subject_id) REFERENCES subjects(subject_id)
);

CREATE TABLE populations (
    population_id INTEGER PRIMARY KEY AUTOINCREMENT,
    population_name TEXT NOT NULL UNIQUE
);

CREATE TABLE cell_counts (
    sample_id TEXT NOT NULL,
    population_id INTEGER NOT NULL,
    count INTEGER NOT NULL,
    PRIMARY KEY (sample_id, population_id),
    FOREIGN KEY (sample_id) REFERENCES samples(sample_id),
    FOREIGN KEY (population_id) REFERENCES populations(population_id)
);

CREATE INDEX idx_subjects_filters ON subjects(project, condition, treatment, response, sex);
CREATE INDEX idx_samples_filters ON samples(sample_type, time_from_treatment_start, subject_id);
CREATE INDEX idx_counts_population ON cell_counts(population_id, sample_id);
'''


def validate_columns(df: pd.DataFrame) -> None:
    required = {
        'project', 'subject', 'condition', 'age', 'sex', 'treatment', 'response',
        'sample', 'sample_type', 'time_from_treatment_start', *CELL_COLUMNS
    }
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(f'Missing required columns in CSV: {sorted(missing)}')


def load_dataframe() -> pd.DataFrame:
    if not CSV_PATH.exists():
        raise FileNotFoundError(f'Input file not found: {CSV_PATH}')
    df = pd.read_csv(CSV_PATH)
    validate_columns(df)
    return df


def initialize_database(conn: sqlite3.Connection) -> None:
    conn.executescript(SCHEMA_SQL)
    conn.commit()


def populate_database(conn: sqlite3.Connection, df: pd.DataFrame) -> None:
    subjects = (
        df[['subject', 'project', 'condition', 'age', 'sex', 'treatment', 'response']]
        .drop_duplicates(subset=['subject'])
        .rename(columns={'subject': 'subject_id'})
    )

    samples = (
        df[['sample', 'subject', 'sample_type', 'time_from_treatment_start']]
        .drop_duplicates(subset=['sample'])
        .rename(columns={'sample': 'sample_id', 'subject': 'subject_id'})
    )

    populations = pd.DataFrame({'population_name': CELL_COLUMNS})

    long_counts = (
        df[['sample', *CELL_COLUMNS]]
        .melt(id_vars=['sample'], value_vars=CELL_COLUMNS,
              var_name='population_name', value_name='count')
        .rename(columns={'sample': 'sample_id'})
    )

    subjects.to_sql('subjects', conn, if_exists='append', index=False)
    samples.to_sql('samples', conn, if_exists='append', index=False)
    populations.to_sql('populations', conn, if_exists='append', index=False)

    pop_lookup = pd.read_sql_query('SELECT population_id, population_name FROM populations', conn)
    long_counts = long_counts.merge(pop_lookup, on='population_name', how='left')
    long_counts[['sample_id', 'population_id', 'count']].to_sql(
        'cell_counts', conn, if_exists='append', index=False
    )
    conn.commit()


def main() -> None:
    df = load_dataframe()
    with sqlite3.connect(DB_PATH) as conn:
        initialize_database(conn)
        populate_database(conn, df)
    print(f'Created database: {DB_PATH.name}')


if __name__ == '__main__':
    main()
