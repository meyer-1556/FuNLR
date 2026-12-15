# FuNLR 0.5.0a4 — maintenance alpha

This version carries forward the October 0.5.0a3 snapshot. Compared with 0.5.0a2, it consolidates the duplicate example files, restores the GitHub workflows and issue templates, and simplifies file hashing. The 0.5.0a4 changes focus on release consistency, documentation and the CI runner. They do not change the scientific rules.

## What to review

- [A reporting test](../tests/test_report.py#L100-L112) illustrates why recorded completion and verified output integrity are separate.
- [New metadata tests](../tests/test_release_metadata.py) compare release identifiers across the package, installer, recipes, citation and current documentation.
- The [post-install check](INSTALLATION.md#combined-installation-self-test) distinguishes executable checks from bundled file verification. It does not run an analysis.
- [Validation](VALIDATION.md) distinguishes checks of this version from earlier installed-wheel and external-tool demonstrations.

## Before use

Use a fresh run directory for a new software version. External executables and production profiles are not supplied by the Python wheel. See [installation](INSTALLATION.md), [database availability](DATABASES.md) and [the roadmap](ROADMAP.md). This is an alpha; regression checks do not establish biological sensitivity or specificity.

See [LICENSE](../LICENSE), [NOTICE](../NOTICE), [CITATION.cff](../CITATION.cff) and the [changelog](../CHANGELOG.md).
