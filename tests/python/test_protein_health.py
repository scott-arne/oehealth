"""Tests for the protein health assessments and suite in the Python bindings."""

import gc

import pytest

import oehealth

HEALTH_ASSESSMENTS = [
    (oehealth.MissingAtomAssessment, "missing_atoms"),
    (oehealth.ChainBreakAssessment, "chain_breaks"),
    (oehealth.PeptideOmegaAssessment, "peptide_omega"),
    (oehealth.CaChiralityAssessment, "ca_chirality"),
    (oehealth.CbetaDeviationAssessment, "cbeta_deviation"),
]

SUITE_CHILDREN = ["protein_geometry", *(name for _, name in HEALTH_ASSESSMENTS)]


class TestHealthAssessments:
    """Each health assessment runs on crambin and passes."""

    @pytest.mark.parametrize(("factory", "name"), HEALTH_ASSESSMENTS)
    def test_run_on_crambin(self, crambin, factory, name):
        result = factory().Run(crambin)
        assert result.assessment == name
        assert result.status == oehealth.Status_PASS
        assert len(result.findings) == 0
        assert len(result.metrics) > 0

    def test_counts_on_crambin(self, crambin):
        def metrics(assessment):
            return {m.name: m.value for m in assessment.Run(crambin).metrics}

        assert metrics(oehealth.MissingAtomAssessment())["n_residues_checked"] == 46
        assert metrics(oehealth.ChainBreakAssessment())["n_links_checked"] == 45
        assert metrics(oehealth.PeptideOmegaAssessment())["n_peptides"] == 45
        assert metrics(oehealth.CaChiralityAssessment())["n_assessed"] == 42
        assert metrics(oehealth.CbetaDeviationAssessment())["n_assessed"] == 42


class TestHealthOptions:
    """Health options come back by value and are validated in C++."""

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (oehealth.MissingAtomAssessment, oehealth.MissingAtomOptions),
            (oehealth.ChainBreakAssessment, oehealth.ChainBreakOptions),
        ],
    )
    def test_finding_severity(self, factory, options_type):
        assert factory().GetOptions().finding_severity == oehealth.Severity_WARNING
        options = options_type()
        options.finding_severity = oehealth.Severity_INFO
        assessment = factory(options)
        returned = assessment.GetOptions()
        gc.collect()
        assert returned.this.own()
        assert returned.finding_severity == oehealth.Severity_INFO
        returned.finding_severity = oehealth.Severity_ERROR
        assert assessment.GetOptions().finding_severity == oehealth.Severity_INFO

    @pytest.mark.parametrize(
        ("factory", "options_type"),
        [
            (oehealth.MissingAtomAssessment, oehealth.MissingAtomOptions),
            (oehealth.ChainBreakAssessment, oehealth.ChainBreakOptions),
        ],
    )
    def test_invalid_severity_raises_value_error(self, factory, options_type):
        options = options_type()
        options.finding_severity = 7
        with pytest.raises(ValueError):
            factory(options)

    def test_cbeta_deviation_options(self):
        assessment = oehealth.CbetaDeviationAssessment()
        options = assessment.GetOptions()
        assert options.this.own()
        assert options.warning_deviation == pytest.approx(0.25)
        options.warning_deviation = 0.3
        assert assessment.GetOptions().warning_deviation == pytest.approx(0.25)
        assert oehealth.CbetaDeviationAssessment(options).GetOptions().warning_deviation == (
            pytest.approx(0.3)
        )
        options.warning_deviation = 0.0
        with pytest.raises(ValueError):
            oehealth.CbetaDeviationAssessment(options)


class TestProteinHealthSuite:
    """make_protein_health_suite nests protein_geometry and the five checks."""

    def test_children(self):
        suite = oehealth.make_protein_health_suite()
        assert suite.GetName() == "protein_health"
        assert [child.GetName() for child in suite.GetChildren()] == SUITE_CHILDREN

    @pytest.mark.parametrize("severity", [oehealth.Severity_WARNING, oehealth.Severity_INFO])
    def test_run_on_crambin(self, crambin, severity):
        result = oehealth.make_protein_health_suite(severity).Run(crambin)
        assert [child.assessment for child in result.children] == SUITE_CHILDREN
        assert all(child.status == oehealth.Status_PASS for child in result.children[1:])
        assert result.status == result.children[0].status
        data = result.to_dict()
        assert len(data["children"]) == 6
        assert len(data["children"][0]["children"]) == 5
