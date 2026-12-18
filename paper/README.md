# Language Sampling as a Measurement Problem

Working repository for the theoretical, methodological, and empirical paper on
language sampling in typology, accompanied by SAMBA (`samba_sampler`) as an open
reference implementation.

**Target venue:** *Linguistic Typology* (De Gruyter) or *Language Dynamics and Change*.

## Layout

| Path | Content |
| --- | --- |
| `OUTLINE.md` | Approved 6-section blueprint, word budgets, planned figures and tables |
| `DRAFTING.md` | Architectural decisions, open work items, and prose style constraints |
| `REFEREES.md` | Anticipated reviewer objections and how the manuscript addresses them |
| `text/manuscript.md` | Manuscript source (Pandoc Markdown with `⟦fact⟧` placeholders) |
| `FACTS_generated.md` | Machine-generated facts table (do not edit by hand) |
| `refs.bib` | BibTeX bibliography |
| `analysis/facts.py` | Generates `FACTS_generated.md` from `../data/bundle/` and `data/` |
| `analysis/fill_facts.py` | Replaces `⟦key⟧` / `⟦key:N⟧` placeholders from `FACTS_generated.md` |
| `analysis/check_numbers.py` | Verifies that every numeric claim in the manuscript comes from a fact |
| `data/` | Experiment outputs and published-sample lists (generated or pinned) |
| `figs/` | Publication figures (generated from `data/`) |

## Workflow

1. Run empirical analyses into `data/`.
2. Regenerate facts: `python3 analysis/facts.py`
3. Fill and verify manuscript numbers:
   ```bash
   mkdir -p build
   python3 analysis/fill_facts.py text/manuscript.md build/manuscript-filled.md
   python3 analysis/check_numbers.py build/manuscript-filled.md
   ```
