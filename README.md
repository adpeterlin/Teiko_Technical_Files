# Teiko Technical Immune Cell Analysis Project

This project loads `cell-count.csv` into SQLite, computes per-sample immune cell relative frequencies, performs responder/non-responder statistics for melanoma PBMC samples treated with **miraclib**, generates output files for grading, and serves an interactive Streamlit dashboard.

## AI Assistance Disclosure

I approached this assignment using AI-assisted programming tools (ChatGPT) during the development process. I used these tools to help structure code, troubleshoot issues, and iterate on implementation ideas. My role was to guide the development process, evaluate the outputs, modify them as needed, and ensure the final pipeline and dashboard function correctly and meet the assignment requirements. Rather than reflecting my ability to code in Python (of which I have little experience), the end result demonstrates my ability to use modern development tools to solve technical problems effectively.

## Repository contents

- `load_data.py` - initializes SQLite and loads the CSV into normalized tables
- `analysis_pipeline.py` - generates the summary table, statistics, subset outputs, and plots
- `app.py` - Streamlit dashboard
- `requirements.txt` - Python dependencies
- `Makefile` - required grading targets
- `cell-count.csv` - input dataset
- `outputs/` - generated outputs after running the pipeline
- `sql/` - directory is reserved for future SQL scripts. In this implementation, schema creation and queries are defined directly within the Python pipeline for simplicity

## How to run

### 1) Install dependencies

```bash
make setup
```

### 2) Run the full pipeline

```bash
make pipeline
```

This will:
1. Create `cell_counts.db`
2. Load all rows from `cell-count.csv`
3. Generate:
   - `outputs/summary_table.csv`
   - `outputs/population_response_stats.csv`
   - `outputs/response_boxplots.png`
   - `outputs/baseline_melanoma_miraclib_pbmc_time0.csv`
   - `outputs/baseline_summary.json`
   - `outputs/analysis_summary.md`

### 3) Start the dashboard

```bash
make dashboard
```

Then open the dashboard at:

- local: `http://localhost:8501`
- GitHub Codespaces: use the forwarded port URL for port 8501

Dashboard link: `http://localhost:8501`

## Database schema

The input file is a single wide table, but the database is intentionally normalized to support scale and future analytics.

### Tables

#### `subjects`
One row per subject.
- `subject_id` (PK)
- `project`
- `condition`
- `age`
- `sex`
- `treatment`
- `response`

#### `samples`
One row per biological sample.
- `sample_id` (PK)
- `subject_id` (FK -> subjects)
- `sample_type`
- `time_from_treatment_start`

#### `populations`
Lookup table for immune populations.
- `population_id` (PK)
- `population_name` (unique)

#### `cell_counts`
Fact table containing the measured count for a sample/population pair.
- `sample_id` (FK -> samples)
- `population_id` (FK -> populations)
- `count`
- composite PK: (`sample_id`, `population_id`)

## Why this schema

This design separates entities with different grain:
- subject-level attributes live in `subjects`
- sample-level attributes live in `samples`
- cell measurements live in `cell_counts`
- controlled vocabulary lives in `populations`

That makes the model easier to extend when there are:
- hundreds of projects
- thousands or millions of samples
- additional populations
- repeated samples per subject
- additional assays or analysis modules

For example, if future work adds flow cytometry panels, cytokine measurements, longitudinal models, or ML features, new fact tables can be added without redesigning the existing database. Indexes were added on common filter columns to keep cohort queries efficient.

## Code structure and design rationale

### `load_data.py`
- validates required columns
- creates the SQLite schema from scratch
- reshapes wide cell-count columns into a long format for `cell_counts`
- loads all data directly into SQLite

### `analysis_pipeline.py`
- builds the Part 2 summary table using SQL joins
- performs Part 3 statistics on melanoma + miraclib + PBMC samples
- uses a Mann-Whitney U test for responder vs non-responder comparison because relative-frequency distributions do not need to be assumed normal
- applies Benjamini-Hochberg FDR correction across the five population tests
- creates a static boxplot image and machine-readable CSV/JSON outputs
- computes the Part 4 baseline subset summaries

### `app.py`
- reads generated output files
- exposes the summary table interactively
- shows responder/non-responder plots
- summarizes the required baseline subset outputs

## Notes on input column names

The prompt refers to fields such as `sample_id`, `indication`, and `gender`, but the provided CSV uses:
- `sample`
- `condition`
- `sex`

The code uses the actual CSV column names and maps them conceptually to the requested meaning.

## Statistical method used in Part 3

Subset analyzed:
- `condition = melanoma`
- `treatment = miraclib`
- `sample_type = PBMC`
- `response in ('yes', 'no')`

For each population, the pipeline compares relative frequencies between responders and non-responders using a two-sided Mann-Whitney U test, then controls false discovery with Benjamini-Hochberg correction.

## Expected key output for Part 4

After running `make pipeline`, the required baseline value is stored in `outputs/baseline_summary.json`.

For the provided dataset, the average number of **B cells** among **melanoma males**, **responders**, at **time = 0** is:

- `10401.28`
