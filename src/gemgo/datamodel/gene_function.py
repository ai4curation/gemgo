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
version = "0.2.0"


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


class LocationQualifierEnum(str, Enum):
    LOCATED_IN = "LOCATED_IN"
    PART_OF = "PART_OF"
    IS_ACTIVE_IN = "IS_ACTIVE_IN"
    COLOCALIZES_WITH = "COLOCALIZES_WITH"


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
    gene_ids: Optional[list[str]] = Field(default=None, description="""Identifiers that metabolic models use for this gene, as CURIEs: OLN (UniProt ordered locus name, such as b0004 or YGR240C), ORF (UniProt ORF name, such as PomBase systematic ids and fly CG numbers), NCBIGene, FlyBase, ENSEMBL (gene id, version stripped), SGD, PomBase, symbol (the gene symbol).""")
    review: Optional[str] = Field(default=None, description="""Path or URL of the gene review this record draws on, if any.""")
    reviewed: Optional[bool] = Field(default=None, description="""True when a gene review contributed to the record, so that statuses other than UNREVIEWED are meaningful.""")
    activities: Optional[list[Activity]] = Field(default=None)
    locations: Optional[list[Location]] = Field(default=None)

    @field_validator('gene_ids')
    def pattern_gene_ids(cls, v):
        pattern=re.compile(r"^(OLN|ORF|NCBIGene|FlyBase|ENSEMBL|SGD|PomBase|symbol):.+$")
        if isinstance(v, list):
            for element in v:
                if isinstance(element, str) and not pattern.search(element):
                    err_msg = f"Invalid gene_ids format: {element}"
                    raise ValueError(err_msg)
        elif isinstance(v, str) and not pattern.search(v):
            err_msg = f"Invalid gene_ids format: {v}"
            raise ValueError(err_msg)
        return v


class Activity(ConfiguredBaseModel):
    """
    One catalytic or transport activity of the gene product. An activity is identified by its Rhea reactions when it has any, and otherwise by its GO molecular function term.
    """
    molecular_function: Optional[Term] = Field(default=None, description="""GO molecular function term.""")
    reactions: Optional[list[str]] = Field(default=None, description="""Rhea reaction CURIEs, as master (undirected) identifiers. Rhea compound identifiers (RHEA-COMP) are not reactions and never belong here.""")
    ec_numbers: Optional[list[str]] = Field(default=None, description="""EC numbers as CURIEs, such as EC:4.2.3.1 or EC:4.1.1.-.""")
    qualifier: Optional[ActivityQualifierEnum] = Field(default=None, description="""Whether the gene product carries out the activity itself or only as part of a complex.""")
    participants: Optional[list[Participant]] = Field(default=None, description="""Chemical participants stated by the source (GO-CAM has_input and has_output), as the source states them; they may repeat chemicals of the activity's Rhea reactions. When several source activities merge into one activity, each participant names the source activity it came from in ``record``, so that a consumer can rebuild each one.""")
    occurs_in: Optional[list[Term]] = Field(default=None, description="""GO cellular component terms where this activity occurs.""")
    status: Optional[CurationStatusEnum] = Field(default=None, description="""The reconciled judgement of the activity.""")
    support: Optional[list[Support]] = Field(default=None)

    @field_validator('reactions')
    def pattern_reactions(cls, v):
        pattern=re.compile(r"^RHEA:[0-9]+$")
        if isinstance(v, list):
            for element in v:
                if isinstance(element, str) and not pattern.search(element):
                    err_msg = f"Invalid reactions format: {element}"
                    raise ValueError(err_msg)
        elif isinstance(v, str) and not pattern.search(v):
            err_msg = f"Invalid reactions format: {v}"
            raise ValueError(err_msg)
        return v

    @field_validator('ec_numbers')
    def pattern_ec_numbers(cls, v):
        pattern=re.compile(r"^EC:[0-9]+\.([0-9]+|-)\.([0-9]+|-)\.(n?[0-9]+|-)$")
        if isinstance(v, list):
            for element in v:
                if isinstance(element, str) and not pattern.search(element):
                    err_msg = f"Invalid ec_numbers format: {element}"
                    raise ValueError(err_msg)
        elif isinstance(v, str) and not pattern.search(v):
            err_msg = f"Invalid ec_numbers format: {v}"
            raise ValueError(err_msg)
        return v


class Participant(ConfiguredBaseModel):
    chemical: str = Field(default=..., description="""ChEBI CURIE.""")
    label: Optional[str] = Field(default=None)
    role: Optional[ParticipantRoleEnum] = Field(default=None)
    record: Optional[str] = Field(default=None, description="""The source activity that states this participant (for GO-CAM, the model and activity id, as in Support.record). Participants with the same record belong to one reaction; participants without a record are taken as one group.""")


class Location(ConfiguredBaseModel):
    """
    A cellular component where the gene product is found.
    """
    term: Term = Field(default=...)
    qualifier: Optional[LocationQualifierEnum] = Field(default=None, description="""The relation of the annotation. Consumers that compare locations usually leave out COLOCALIZES_WITH.""")
    status: Optional[CurationStatusEnum] = Field(default=None)
    support: Optional[list[Support]] = Field(default=None)


class Support(ConfiguredBaseModel):
    """
    One source statement behind an activity or location.
    """
    source: SourceEnum = Field(default=...)
    evidence_code: Optional[str] = Field(default=None, description="""GO evidence code (IDA, IEA, ...) or ECO CURIE, as the source gives it. Consumers that select experimental evidence must accept both forms.""")
    reference: Optional[str] = Field(default=None, description="""Reference CURIE (PMID, GO_REF, DOI).""")
    record: Optional[str] = Field(default=None, description="""The source record: a GO-CAM activity id, a GOA row key, a UniProt comment, a review row.""")
    derived_from_uniprot: Optional[bool] = Field(default=None, description="""True for GO annotations derived from UniProt's own annotations, so that a consumer can exclude them as non-independent: EC numbers (GO_REF:0000003), Rhea reactions (GO_REF:0000116), keywords (GO_REF:0000043), subcellular locations (GO_REF:0000044), and merged electronic rows (GO_REF:0000120) whose with/from sources all start with EC:, RHEA:, UniProtKB-SubCell: or UniProtKB-KW:. Ortholog projections (UniProtKB:, ensembl:) stay independent.""")
    review_action: Optional[str] = Field(default=None, description="""The review's action on this statement (ACCEPT, MODIFY, REMOVE, ...), or CORE_FUNCTION for a function that the review lists as core. MODIFY marks both a replaced term and its replacement; the status tells them apart (OVER_ANNOTATED or REMOVED, against ASSERTED).""")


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
