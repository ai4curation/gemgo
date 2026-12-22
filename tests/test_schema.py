"""The gene function schema loads and validates a minimal record."""

from pathlib import Path

import yaml
from linkml_runtime.utils.schemaview import SchemaView

SCHEMA = Path(__file__).parents[1] / "src/gemgo/schema/gene_function.yaml"


def test_schema_has_root():
    sv = SchemaView(str(SCHEMA))
    assert "GeneFunctionSet" in sv.all_classes()


def test_minimal_record_validates():
    from linkml.validator import validate

    record = yaml.safe_load(
        """
taxon: {id: "NCBITaxon:83333", label: Escherichia coli K-12}
genes:
  - id: "UniProtKB:P00934"
    symbol: thrC
    gene_ids: ["OLN:b0004"]
    activities:
      - reactions: ["RHEA:10840"]
        ec_numbers: ["EC:4.2.3.1"]
        molecular_function: {id: "GO:0004795", label: threonine synthase activity}
        qualifier: ENABLES
        status: ASSERTED
        support:
          - {source: UNIPROT_CATALYTIC_ACTIVITY, evidence_code: "ECO:0000269"}
"""
    )
    report = validate(record, str(SCHEMA), "GeneFunctionSet")
    assert not report.results, [r.message for r in report.results]
