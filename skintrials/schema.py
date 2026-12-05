"""The extraction schema every trial and paper is tagged with."""
from typing import Literal

from pydantic import BaseModel, Field

TissueState = Literal[
    "sun_protected",        # normal / photoprotected skin, often a control site
    "sun_damaged_field",    # photodamage, field cancerization, solar elastosis
    "actinic_keratosis",
    "cscc_in_situ",         # Bowen's disease / SCC in situ
    "cscc_invasive",        # primary invasive cSCC (resectable)
    "cscc_advanced",        # locally advanced, unresectable or metastatic cSCC
]

InterventionClass = Literal[
    "topical_field_therapy",       # 5-FU, imiquimod, diclofenac, tirbanibulin, calcipotriene combos
    "photodynamic_therapy",        # ALA / MAL / daylight PDT
    "pd1_pdl1_immunotherapy",      # cemiplimab, pembrolizumab, cosibelimab ...
    "egfr_inhibitor",              # cetuximab ...
    "chemoprevention",             # nicotinamide, acitretin, sunscreen, polypodium
    "procedural",                  # cryo, laser, peel, surgery
    "radiotherapy",
    "intralesional_or_oncolytic",
    "other",
    "none_observational",
]

Setting = Literal[
    "prevention", "field_treatment", "lesion_treatment", "neoadjuvant", "adjuvant",
    "advanced_disease_treatment", "diagnostic_or_biomarker", "observational", "other",
]


class Tags(BaseModel):
    tissue_states: list[TissueState] = Field(
        description="Every tissue state the study enrols, treats or samples. "
                    "Include sun_protected only if sun-protected skin is actually studied "
                    "(e.g. as a biopsy control), not just mentioned.")
    intervention_classes: list[InterventionClass] = Field(
        description="Classes of the interventions tested. Use none_observational for studies with no intervention.")
    drugs: list[str] = Field(
        description="Generic names of medicines tested, lower-case (e.g. 'cemiplimab', '5-fluorouracil'). "
                    "Brand names converted to generic. Empty if none.")
    setting: Setting = Field(description="The main clinical setting of the study.")
    immunosuppressed_population: bool = Field(
        description="True if the study specifically enrols organ transplant recipients or other immunosuppressed patients.")
    compares_sun_protected_vs_damaged: bool = Field(
        description="True if the study directly compares sun-protected with sun-damaged skin (or lesions).")
    one_line_summary: str = Field(description="One plain-English sentence, max 30 words: what is tested, in whom.")
