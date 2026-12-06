"""The POWHEG input cards in powheg/cards/ (see powheg/README.md).

The repository keeps two example cards; the thesis used 30. `card_for` turns an example into the
card of any run of the energy scan by changing the lines of the README table ("Which lines to
change for what"). The first tests need nothing but this repository: the examples use the
energy, scale points and PDF members of the YADISM calculator. The last test rebuilds all 30
production cards with `card_for` and compares them with the copies in the thesis data folder.
"""
import hashlib
import math
import re
from pathlib import Path

import pytest

from uhedis.settings import SCALE_POINTS, Settings, parse_energy

POWHEG = Path(__file__).resolve().parent.parent / "powheg"
EXAMPLES = {"nominal": POWHEG / "cards" / "nominal_500PeV_PDF4LHC21.input",
            "pdf_reweighting": POWHEG / "cards" / "pdf_reweighting_500PeV_PDF4LHC21.input"}

ENERGIES = ("50PeV", "100PeV", "200PeV", "300PeV", "500PeV")
PDF_SETS = {93100: 40, 14000: 58, 331100: 100}   # LHAPDF id of the set: number of error members
# The 300 PeV production started from the integration grid of an earlier 300 PeV run.
AT_300PEV = {"use-old-grid": "1", "ncall2": "100000", "itmx2": "1", "nubound": "20000"}
# Lines that only steer how the seeds are run in stages; the production cards ran without them.
STAGING = ("parallelstage", "xgriditeration")


def parse_weight(line):
    """'<weight id='pdf001' > renscfact=1.0 facscfact=1.0 lhapdf=93101 </weight>'
    -> ('pdf001', {'renscfact': 1.0, 'facscfact': 1.0, 'lhapdf': 93101.0})"""
    weight_id = re.search(r"id='([^']*)'", line).group(1)
    body = re.search(r">(.*)</weight>", line).group(1)
    fields = dict(item.split("=") for item in body.split() if "=" in item)
    return weight_id, {key: fortran_number(value) for key, value in fields.items()}


def read_card(path):
    """({key: value}, [parsed weights]) of a POWHEG card, without comments and blank lines."""
    settings, weights = {}, []
    for line in Path(path).read_text().splitlines():
        line = line.split("!")[0].strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("<weight"):
            weights.append(parse_weight(line))
        elif not line.startswith("<"):
            key, value = line.split()[:2]
            settings[key] = value
    return settings, weights


def fortran_number(text):
    """ "0.5d0" -> 0.5 (Fortran double-precision notation)."""
    return float(text.lower().replace("d", "e"))


def card_for(kind, pdf_id, energy):
    """The card of one production run: an example card with the lines of the README table changed."""
    settings, weights = read_card(EXAMPLES[kind])
    s_gev2 = Settings(e_nu_gev=parse_energy(energy)).s_gev2
    settings["ebeam1"] = settings["ebeam2"] = f"{math.sqrt(s_gev2) / 2:.10f}d0"
    settings["Qmax"] = f"{s_gev2:.12f}d0"
    settings["lhans1"] = settings["lhans2"] = str(pdf_id)
    if energy == "300PeV":
        settings.update(AT_300PEV)
    if kind == "pdf_reweighting":
        weights = [("1", {})] + [
            (f"pdf{k:03d}", {"renscfact": 1.0, "facscfact": 1.0, "lhapdf": float(pdf_id + k)})
            for k in range(1, PDF_SETS[pdf_id] + 1)]
    return settings, weights


def test_example_cards_use_the_settings_of_the_calculator():
    nominal, scale_weights = read_card(EXAMPLES["nominal"])
    reweighting, pdf_weights = read_card(EXAMPLES["pdf_reweighting"])

    # The beams: sqrt(s)/2 each, with s computed exactly as in the YADISM calculator.
    s_gev2 = Settings(e_nu_gev=parse_energy("500PeV")).s_gev2
    for card in (nominal, reweighting):
        assert card["ebeam1"] == card["ebeam2"] == f"{math.sqrt(s_gev2) / 2:.10f}d0"
        assert card["Qmax"] == f"{s_gev2:.12f}d0"     # the upper cut, which takes the value of Q2 = s
        assert card["lhans1"] == card["lhans2"] == "93100"
        # PYTHIA: dipole recoil (py8shower 1), QED off, hadronization on with decays off.
        assert (card["py8shower"], card["py8QED"], card["py8had"]) == ("1", "0", "2")

    # Nominal: "default" plus the six scale variations of uhedis.settings.SCALE_POINTS.
    assert len(scale_weights) == 7
    varied = {(fields["renscfact"], fields["facscfact"]) for _, fields in scale_weights[1:]}
    assert varied | {(1.0, 1.0)} == set(SCALE_POINTS.values())

    # Reweighting: one weight per error member, in order, lhapdf = id + 1 ... id + 40.
    assert [int(fields["lhapdf"]) for _, fields in pdf_weights[1:]] == list(range(93101, 93141))

    # Seeds are run in stages: the examples start at stage 1, first grid iteration.
    for card in (nominal, reweighting):
        assert (card["parallelstage"], card["xgriditeration"]) == ("1", "1")

    # The two examples differ only in the weight list and its two memory settings.
    changed = {key for key in nominal.keys() | reweighting.keys()
               if nominal.get(key) != reweighting.get(key)}
    assert changed == {"rwl_group_events", "lhapdf6maxsets"}
    assert (reweighting["rwl_group_events"], reweighting["lhapdf6maxsets"]) == ("110", "50")


@pytest.mark.parametrize("kind", sorted(EXAMPLES))
def test_card_for_returns_the_example_at_its_own_settings(kind):
    assert card_for(kind, 93100, "500PeV") == read_card(EXAMPLES[kind])


PRODUCTION = "stbc/powheg-results/m4_20261020"


def without_staging(card):
    settings, weights = card
    return {key: value for key, value in settings.items() if key not in STAGING}, weights


@pytest.mark.thesis_data
def test_the_rules_rebuild_every_production_card(thesis_hub):
    production = thesis_hub / PRODUCTION
    for kind in EXAMPLES:
        source = "rwl" if kind == "pdf_reweighting" else "nominal"
        for pdf_id in PDF_SETS:
            for energy in ENERGIES:
                captured = production / source / str(pdf_id) / energy / "powheg.input-save"
                assert without_staging(read_card(captured)) == \
                    without_staging(card_for(kind, pdf_id, energy)), captured

    # The analysis: its sha256 is the one recorded for the deployed program.
    deployed = {line.split()[1].rsplit("/", 1)[-1]: line.split()[0] for line in
                (production / "campaign_root/provenance/DEPLOYED_PROGRAM_SHA256SUMS.txt")
                .read_text().splitlines() if line.strip()}
    analysis = (POWHEG / "pwhg_analysis_forwardhadron.f").read_bytes()
    assert hashlib.sha256(analysis).hexdigest() == deployed["pwhg_analysis_forwardhadron.f"]

    # The PYTHIA steering file is the same in every run.
    steering = (POWHEG / "main31.cmnd").read_bytes()
    for captured in production.glob("*/*/*/main31.cmnd"):
        assert captured.read_bytes() == steering, captured
