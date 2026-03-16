from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parent
DB_PATH = ROOT / 'cell_counts.db'
OUTPUT_DIR = ROOT / 'outputs'
OUTPUT_DIR.mkdir(exist_ok=True)

SUMMARY_SQL = '''
WITH sample_totals AS (
    SELECT
        s.sample_id AS sample,
        SUM(cc.count) AS total_count
    FROM samples s
    JOIN cell_counts cc ON cc.sample_id = s.sample_id
    GROUP BY s.sample_id
)
SELECT
    s.sample_id AS sample,
    st.total_count,
    p.population_name AS population,
    cc.count,
    ROUND((cc.count * 100.0) / st.total_count, 6) AS percentage,
    subj.project,
    subj.subject_id AS subject,
    subj.condition,
    subj.age,
    subj.sex,
    subj.treatment,
    subj.response,
    s.sample_type,
    s.time_from_treatment_start
FROM samples s
JOIN subjects subj ON subj.subject_id = s.subject_id
JOIN cell_counts cc ON cc.sample_id = s.sample_id
JOIN populations p ON p.population_id = cc.population_id
JOIN sample_totals st ON st.sample = s.sample_id
ORDER BY s.sample_id, p.population_name;
'''

BASELINE_SQL = '''
SELECT
    subj.project,
    subj.subject_id AS subject,
    subj.response,
    subj.sex,
    s.sample_id AS sample,
    s.time_from_treatment_start,
    s.sample_type,
    subj.condition,
    subj.treatment,
    b.count AS b_cell_count
FROM samples s
JOIN subjects subj ON subj.subject_id = s.subject_id
JOIN cell_counts b ON b.sample_id = s.sample_id
JOIN populations p ON p.population_id = b.population_id
WHERE subj.condition = 'melanoma'
  AND subj.treatment = 'miraclib'
  AND s.sample_type = 'PBMC'
  AND s.time_from_treatment_start = 0
  AND p.population_name = 'b_cell'
ORDER BY subj.project, s.sample_id;
'''


def load_summary(conn: sqlite3.Connection) -> pd.DataFrame:
    return pd.read_sql_query(SUMMARY_SQL, conn)



def part3_statistics(summary_df: pd.DataFrame) -> pd.DataFrame:
    analysis_df = summary_df[
        (summary_df['condition'] == 'melanoma')
        & (summary_df['treatment'] == 'miraclib')
        & (summary_df['sample_type'] == 'PBMC')
        & (summary_df['response'].isin(['yes', 'no']))
    ].copy()

    results = []
    for population, group in analysis_df.groupby('population', sort=True):
        responders = group.loc[group['response'] == 'yes', 'percentage']
        non_responders = group.loc[group['response'] == 'no', 'percentage']
        stat, p_value = mannwhitneyu(responders, non_responders, alternative='two-sided')
        results.append(
            {
                'population': population,
                'n_responders': int(responders.shape[0]),
                'n_non_responders': int(non_responders.shape[0]),
                'mean_responders': round(float(responders.mean()), 6),
                'mean_non_responders': round(float(non_responders.mean()), 6),
                'median_responders': round(float(responders.median()), 6),
                'median_non_responders': round(float(non_responders.median()), 6),
                'mw_u_statistic': float(stat),
                'p_value': float(p_value),
            }
        )

    stats_df = pd.DataFrame(results).sort_values('p_value').reset_index(drop=True)
    m = len(stats_df)
    adjusted = stats_df['p_value'] * m / pd.Series(range(1, m + 1), dtype=float)
    adjusted = adjusted.iloc[::-1].cummin().iloc[::-1].clip(upper=1.0)
    stats_df['p_value_fdr_bh'] = adjusted.round(10)
    stats_df['significant_fdr_0_05'] = stats_df['p_value_fdr_bh'] < 0.05
    return stats_df



def make_boxplot(summary_df: pd.DataFrame) -> None:
    plot_df = summary_df[
        (summary_df['condition'] == 'melanoma')
        & (summary_df['treatment'] == 'miraclib')
        & (summary_df['sample_type'] == 'PBMC')
        & (summary_df['response'].isin(['yes', 'no']))
    ].copy()
    populations = ['b_cell', 'cd8_t_cell', 'cd4_t_cell', 'nk_cell', 'monocyte']
    plot_df['response_label'] = plot_df['response'].map({'yes': 'Responder', 'no': 'Non-responder'})

    fig, axes = plt.subplots(1, len(populations), figsize=(22, 5), sharey=True)
    for ax, pop in zip(axes, populations):
        sub = plot_df[plot_df['population'] == pop]
        responder_vals = sub.loc[sub['response'] == 'yes', 'percentage']
        non_vals = sub.loc[sub['response'] == 'no', 'percentage']
        ax.boxplot([responder_vals, non_vals], tick_labels=['Responder', 'Non-responder'])
        ax.set_title(pop)
        ax.set_xlabel('Group')
        ax.tick_params(axis='x', rotation=25)
    axes[0].set_ylabel('Relative frequency (%)')
    fig.suptitle('Melanoma PBMC samples treated with miraclib: responder vs non-responder')
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / 'response_boxplots.png', dpi=200, bbox_inches='tight')
    plt.close(fig)



def part4_baseline(conn: sqlite3.Connection) -> dict:
    baseline_df = pd.read_sql_query(BASELINE_SQL, conn)
    result = {
        'total_baseline_samples': int(baseline_df['sample'].nunique()),
        'samples_per_project': {
            str(k): int(v) for k, v in baseline_df.groupby('project')['sample'].nunique().to_dict().items()
        },
        'subjects_per_response': {
            str(k): int(v) for k, v in baseline_df.groupby('response')['subject'].nunique().to_dict().items()
        },
        'subjects_per_sex': {
            str(k): int(v) for k, v in baseline_df.groupby('sex')['subject'].nunique().to_dict().items()
        },
        'melanoma_male_responder_avg_b_cells_time0': round(
            float(
                baseline_df.loc[
                    (baseline_df['sex'] == 'M') & (baseline_df['response'] == 'yes'),
                    'b_cell_count',
                ].mean()
            ),
            2,
        ),
    }
    baseline_df.to_csv(OUTPUT_DIR / 'baseline_melanoma_miraclib_pbmc_time0.csv', index=False)
    return result



def write_markdown_report(stats_df: pd.DataFrame, baseline_result: dict) -> None:
    significant = stats_df.loc[stats_df['significant_fdr_0_05'], 'population'].tolist()
    if significant:
        sig_text = ', '.join(significant)
    else:
        sig_text = 'None of the five populations met the FDR < 0.05 significance threshold.'

    lines = [
        '# Analysis Summary',
        '',
        '## Part 3: Responder vs non-responder comparison',
        '',
        'Comparison subset: melanoma + PBMC + miraclib-treated samples with recorded response.',
        '',
        f'Significant populations after Benjamini-Hochberg correction: {sig_text}',
        '',
        '## Part 4: Baseline melanoma PBMC samples treated with miraclib',
        '',
        f"Total baseline samples: {baseline_result['total_baseline_samples']}",
        f"Samples per project: {baseline_result['samples_per_project']}",
        f"Subjects per response: {baseline_result['subjects_per_response']}",
        f"Subjects per sex: {baseline_result['subjects_per_sex']}",
        f"Average B cells for melanoma male responders at time=0: {baseline_result['melanoma_male_responder_avg_b_cells_time0']:.2f}",
    ]
    (OUTPUT_DIR / 'analysis_summary.md').write_text('\n'.join(lines), encoding='utf-8')



def main() -> None:
    if not DB_PATH.exists():
        raise FileNotFoundError('Database not found. Run load_data.py first.')

    with sqlite3.connect(DB_PATH) as conn:
        summary_df = load_summary(conn)
        summary_df[['sample', 'total_count', 'population', 'count', 'percentage']].to_csv(
            OUTPUT_DIR / 'summary_table.csv', index=False
        )
        stats_df = part3_statistics(summary_df)
        stats_df.to_csv(OUTPUT_DIR / 'population_response_stats.csv', index=False)
        make_boxplot(summary_df)
        baseline_result = part4_baseline(conn)

    with (OUTPUT_DIR / 'baseline_summary.json').open('w', encoding='utf-8') as fh:
        json.dump(baseline_result, fh, indent=2)
    write_markdown_report(stats_df, baseline_result)
    print('Pipeline outputs written to outputs/')


if __name__ == '__main__':
    main()
