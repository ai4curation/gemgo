from __future__ import annotations

import re
import sys
from datetime import (
    date,
    datetime,
    time
)
from decimal import Decimal
from enum import Enum
from typing import (
    Any,
    ClassVar,
    Literal,
    Optional,
    Union
)

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    RootModel,
    SerializationInfo,
    SerializerFunctionWrapHandler,
    field_validator,
    model_serializer
)


metamodel_version = "1.12.0"
version = "0.1.0"


class ConfiguredBaseModel(BaseModel):
    model_config = ConfigDict(
        serialize_by_alias = True,
        validate_by_name = True,
        validate_assignment = True,
        validate_default = True,
        extra = "forbid",
        arbitrary_types_allowed = True,
        use_enum_values = True,
        strict = False,
    )





class LinkMLMeta(RootModel):
    root: dict[str, Any] = {}
    model_config = ConfigDict(frozen=True)

    def __getattr__(self, key:str):
        return getattr(self.root, key)

    def __getitem__(self, key:str):
        return self.root[key]

    def __setitem__(self, key:str, value):
        self.root[key] = value

    def __contains__(self, key:str) -> bool:
        return key in self.root


linkml_meta = None

class ActivityQualifierEnum(str, Enum):
    ENABLES = "ENABLES"
    CONTRIBUTES_TO = "CONTRIBUTES_TO"
    """
    Part of a complex that has the activity.
    """


class ParticipantRoleEnum(str, Enum):
    INPUT = "INPUT"
    OUTPUT = "OUTPUT"
    UNSPECIFIED = "UNSPECIFIED"


class CurationStatusEnum(str, Enum):
    ASSERTED = "ASSERTED"
    """
    Supported and kept as a core function or location.
    """
    NON_CORE = "NON_CORE"
    """
    Supported but peripheral.
    """
    OVER_ANNOTATED = "OVER_ANNOTATED"
    """
    Real in some sense but judged an over-annotation.
    """
    REMOVED = "REMOVED"
    """
    Judged wrong by a review; kept for transparency.
    """
    UNREVIEWED = "UNREVIEWED"
    """
    No review has judged it.
    """


class SourceEnum(str, Enum):
    UNIPROT_CATALYTIC_ACTIVITY = "UNIPROT_CATALYTIC_ACTIVITY"
    UNIPROT_SUBCELLULAR_LOCATION = "UNIPROT_SUBCELLULAR_LOCATION"
    GOA = "GOA"
    GOCAM = "GOCAM"
    AIGR_REVIEW = "AIGR_REVIEW"



class GeneFunctionSet(ConfiguredBaseModel):
    """
    All gene function records for one organism, with provenance.
    """
    taxon: Term = Field(default=..., description="""NCBITaxon term of the organism.""")
    generated_by: Optional[str] = Field(default=None, description="""Name and version of the producing pipeline.""")
    generated_on: Optional[date] = Field(default=None)
    sources: Optional[list[SourceRecord]] = Field(default=None, description="""Upstream files or releases the records were built from.""")
    genes: Optional[list[GeneFunction]] = Field(default=None)


class SourceRecord(ConfiguredBaseModel):
    """
    One upstream input, so that a set can be reproduced.
    """
    name: str = Field(default=...)
    url: Optional[str] = Field(default=None)
    version: Optional[str] = Field(default=None, description="""Release, commit or snapshot identifier.""")
    retrieved: Optional[date] = Field(default=None)
    sha256: Optional[str] = Field(default=None)


class GeneFunction(ConfiguredBaseModel):
    """
    What one gene product does, as a set of activities and locations.
    """
    id: str = Field(default=..., description="""UniProtKB accession CURIE of the canonical gene product.""")
    symbol: Optional[str] = Field(default=None)
    gene_ids: Optional[list[str]] = Field(default=None, description="""Other identifiers that metabolic models use for this gene, as CURIEs (ordered locus names, systematic names, NCBIGene, FlyBase, Ensembl).""")
    review: Optional[str] = Field(default=None, description="""Path or URL of the gene review this record draws on, if any.""")
    activities: Optional[list[Activity]] = Field(default=None)
    locations: Optional[list[Location]] = Field(default=None)


class Activity(ConfiguredBaseModel):
    """
    One catalytic or transport activity of the gene product. An activity is identified by its Rhea reactions when it has any, and otherwise by its GO molecular function term.
    """
    molecular_function: Optional[Term] = Field(default=None, description="""GO molecular function term.""")
    reactions: Optional[list[str]] = Field(default=None, description="""Rhea reaction CURIEs, as master (undirected) identifiers.""")
    ec_numbers: Optional[list[str]] = Field(default=None)
    qualifier: Optional[ActivityQualifierEnum] = Field(default=None, description="""Whether the gene product carries out the activity itself or only as part of a complex.""")
    participants: Optional[list[Participant]] = Field(default=None, description="""Chemical participants stated by the source (GO-CAM has_input and has_output). Participants of a Rhea reaction are not repeated here.""")
    occurs_in: Optional[list[Term]] = Field(default=None, description="""GO cellular component terms where this activity occurs.""")
    status: Optional[CurationStatusEnum] = Field(default=None, description="""The reconciled judgement of the activity.""")
    support: Optional[list[Support]] = Field(default=None)


class Participant(ConfiguredBaseModel):
    chemical: str = Field(default=..., description="""ChEBI CURIE.""")
    label: Optional[str] = Field(default=None)
    role: Optional[ParticipantRoleEnum] = Field(default=None)


class Location(ConfiguredBaseModel):
    """
    A cellular component where the gene product is found.
    """
    term: Term = Field(default=...)
    status: Optional[CurationStatusEnum] = Field(default=None)
    support: Optional[list[Support]] = Field(default=None)


class Support(ConfiguredBaseModel):
    """
    One source statement behind an activity or location.
    """
    source: SourceEnum = Field(default=...)
    evidence_code: Optional[str] = Field(default=None, description="""GO evidence code or ECO CURIE.""")
    reference: Optional[str] = Field(default=None, description="""Reference CURIE (PMID, GO_REF, DOI).""")
    record: Optional[str] = Field(default=None, description="""The source record: a GO-CAM activity id, a GOA row key, a UniProt comment, a review row.""")
    derived_from_uniprot: Optional[bool] = Field(default=None, description="""True for GO annotations derived from UniProt's own EC or Rhea annotations (GO_REF:0000003, GO_REF:0000116), so that a consumer can exclude them as non-independent.""")
    review_action: Optional[str] = Field(default=None, description="""The review's action on this statement (ACCEPT, MODIFY, REMOVE, ...).""")


class Term(ConfiguredBaseModel):
    id: str = Field(default=...)
    label: Optional[str] = Field(default=None)


# Model rebuild
# see https://pydantic-docs.helpmanual.io/usage/models/#rebuilding-a-model
GeneFunctionSet.model_rebuild()
SourceRecord.model_rebuild()
GeneFunction.model_rebuild()
Activity.model_rebuild()
Participant.model_rebuild()
Location.model_rebuild()
Support.model_rebuild()
Term.model_rebuild()
