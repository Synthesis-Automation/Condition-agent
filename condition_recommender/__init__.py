"""Standalone condition-recommendation data and modeling package."""

from .compatibility import (
    CompatibilityAssessment,
    CompatibilityCoverage,
    assess_recipe_compatibility,
)
from .starting_materials import (
    StartingMaterialAssessment,
    StartingMaterialPolicy,
    assess_starting_material,
    load_starting_material_policy,
)
from .core_evaluation import evaluate_reaction_core_index
from .core_eligibility import (
    CoreEligibilityAssessment,
    assess_core_eligibility,
)
from .generic_api import (
    GenericConditionRecommender,
    recommend_generic_conditions,
    recommend_indexed_signature,
)
from .models import (
    AdmissionTier,
    ChemistRankingPreferences,
    ChemistryStatus,
    ConditionIdentity,
    ConditionStageStatus,
    ConditionStatus,
    CoreEligibility,
    FragmentSourceSupport,
    GenericConditionRecommendation,
    GenericRecommendationResult,
    IndexEligibility,
    OutcomeStatus,
    PrecedentIndexScope,
    PrecedentTier,
    ReactionCompletionOption,
    ReactionCompletionProposal,
    ReactionCompletionRequirement,
    ReactionCompletionSelection,
    ReferenceIdentity,
    RecommendationRecord,
    RecommendationScoreTrace,
    RetrievalLevelTrace,
    WeakLabelConditionRecommendation,
    WeakLabelRecommendationResult,
    WeakLabelSourceMatch,
)
from .ranking_preferences import (
    available_ranking_profiles,
    load_chemist_ranking_profiles,
    resolve_ranking_preferences,
)
from .reaction_completion import (
    build_completion_selection,
    build_completed_reaction_smiles,
    propose_reaction_completion,
)
from .recipe_assessment import ReactionRecipeAssessment, assess_reaction_recipe
from .investigation import ConditionEvidenceComparison, compare_condition_evidence
from .weak_label_api import (
    DEFAULT_WEAK_LABEL_RECORDS_PATH,
    generate_weak_label_screening_array,
    load_weak_label_retrieval_rules,
    recommend_weak_label_conditions,
    validate_weak_label_retrieval_rules,
)
from .weak_label_indexing import (
    WeakLabelIndex,
    WeakLabelIndexedObservation,
    WeakLabelParticipant,
    load_weak_label_index,
    weak_label_recipe_catalog_path,
)

from .reaction_precedent_support import (
    ReactionPrecedentEvidence, ReactionPrecedentSupport, assess_reaction_precedent_support,
)
from .step_plausibility import StepPlausibilityAssessment, assess_step_plausibility
from .step_feasibility import EnhancedStepAssessment, EnhancedStepMatch
from .step_recipe_evidence import StepRecipeEvidence, assess_step_recipe_evidence

__all__ = [
    "ReactionPrecedentEvidence", "ReactionPrecedentSupport", "assess_reaction_precedent_support",
    "StepPlausibilityAssessment",
    "EnhancedStepAssessment",
    "EnhancedStepMatch",
    "assess_step_plausibility",
    "StepRecipeEvidence",
    "assess_step_recipe_evidence",
    "StartingMaterialAssessment",
    "StartingMaterialPolicy",
    "assess_starting_material",
    "load_starting_material_policy",
    "ReactionRecipeAssessment",
    "ConditionEvidenceComparison",
    "compare_condition_evidence",
    "AdmissionTier",
    "ChemistRankingPreferences",
    "ChemistryStatus",
    "ConditionStatus",
    "ConditionStageStatus",
    "ConditionIdentity",
    "FragmentSourceSupport",
    "CompatibilityAssessment",
    "CoreEligibilityAssessment",
    "CoreEligibility",
    "GenericConditionRecommendation",
    "GenericConditionRecommender",
    "GenericRecommendationResult",
    "IndexEligibility",
    "OutcomeStatus",
    "PrecedentIndexScope",
    "PrecedentTier",
    "ReactionCompletionOption",
    "ReactionCompletionProposal",
    "ReactionCompletionRequirement",
    "ReactionCompletionSelection",
    "assess_reaction_recipe",
    "ReferenceIdentity",
    "RecommendationRecord",
    "RecommendationScoreTrace",
    "RetrievalLevelTrace",
    "WeakLabelConditionRecommendation",
    "WeakLabelIndex",
    "WeakLabelIndexedObservation",
    "WeakLabelParticipant",
    "WeakLabelRecommendationResult",
    "WeakLabelSourceMatch",
    "DEFAULT_WEAK_LABEL_RECORDS_PATH",
    "available_ranking_profiles",
    "evaluate_reaction_core_index",
    "recommend_generic_conditions",
    "recommend_indexed_signature",
    "load_chemist_ranking_profiles",
    "resolve_ranking_preferences",
    "build_completion_selection",
    "build_completed_reaction_smiles",
    "propose_reaction_completion",
    "generate_weak_label_screening_array",
    "load_weak_label_index",
    "load_weak_label_retrieval_rules",
    "recommend_weak_label_conditions",
    "validate_weak_label_retrieval_rules",
    "weak_label_recipe_catalog_path",
    "assess_recipe_compatibility",
    "CompatibilityCoverage",
    "assess_core_eligibility",
]
