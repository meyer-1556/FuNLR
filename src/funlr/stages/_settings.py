"""Settings consumed by the discovery stages.

The public configuration is the authoritative validated interface. These
defaults also support pure data-transformation helpers.
"""

from funlr.config import DEFAULTS as CONFIG_DEFAULTS

DEFAULTS = {key: CONFIG_DEFAULTS[key] for key in (
    "EVAL_NBD MIN_NBD_ALI_LEN EVAL_NBD_RELAXED MIN_NBD_ALI_LEN_RELAXED "
    "EVAL_PFAM MIN_DOM_ALI_LEN MAX_DOM_I_EVAL PFAM_NBD_SCAN DISCOVERY_MODE "
    "INCLUDE_DESC_KEYWORDS_IN_UNION DESC_KEYWORD_REQUIRE_STRUCTURAL_HINT "
    "DESC_KEYWORD_STRUCTURAL_HINT_MODE DESC_KEYWORD_STRUCTURAL_HINT_SOURCES "
    "DESC_PRIORITY_KEYWORDS_REGEX UNION_INTERSECT_WITH_PROTEOME_IDS "
    "USE_PFAM_ENRICHMENT_FOR_UNION PFAM_ENRICH_MIN_FG_COUNT PFAM_ENRICH_MIN_LOG2FC "
    "PFAM_ENRICH_TOP_N PFAM_ENRICH_BG NBD_MODE ASM_ENABLE ASM_WINDOW_NTERM_AA "
    "ASM_MAX_EVALUE ASM_MIN_BITSCORE ASM_MIN_ALI_LEN NBD_CONF_EV_HIGH "
    "NBD_CONF_COV_HIGH NBD_CONF_EV_MED NBD_CONF_COV_MED"
).split()}


def settings(config):
    values = DEFAULTS.copy()
    values.update(config.scientific_settings())
    return values


def enabled(value):
    return str(value).lower() in {"1", "true"}
