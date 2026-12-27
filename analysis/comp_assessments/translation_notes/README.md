# Stock reviews and manuscript notes

[manuscript.csv](manuscript.csv) fixes the 41 assessment IDs, short
names and stock-specific notes for [Table S1](../results/tables/table_s1.csv).
Keep its order and coverage when reproducing the paper. The
[package registry](../../../inst/translations/registry.csv) describes the
current review tiers and whether a recipe is available. Each packaged
assessment has a short note in [inst/translations](../../../inst/translations/).

The Markdown files here preserve the evidence behind modelling choices,
including failed fits, earlier settings and blocked candidates. Many were
transferred from SAIO without refitting. Their statistics apply only to
the data and models in the original review. The [migration history](../migration/README.md)
records the source snapshots. The [SAIO source reviews](https://github.com/PaulRegular/saio/tree/main/data-raw/source_reviews)
describe official methods, data, units and outstanding extraction issues.

## Finding a review

Most filenames begin with the assessment authority and stock. Some
historical filenames start with `ck_` and use catalogue names. For example,
see [southern Gulf American plaice](ck_dfo_platessoides_4t.md),
[beaked redfish](ck_ices_afwg_mentella_deep_1_2.md),
[central Baltic herring](ck_ices_wgbfas_harengus_bs_25_29_32.md) and
[white hake](ck_nefsc_garmiii_tenuis_gom_gb.md).

- [Curated refresh](curated_refresh.md) records the earlier 35-case review,
  paired fits and decisions on model changes.
- [Northern cod](dfo_cod_2j3kl.md) documents survey selection, timing,
  the M baseline and catch weights. The default baseline uses the full
  series of official mean M estimates. Recheck it for forecasting.
- [NAFO review](nafo_readiness.md) distinguishes source blockers from
  failures after fitting and records a manual continuation.
- [Step 5 review](step5_source_readiness.md) explains why three assessments
  lacked suitable age-specific observations.

For a new or revised assessment, follow the
[translation protocol](../TINYAM_TRANSLATION.md). Record substantive
trials and their outcomes in Git. Keep raw fit caches local.
