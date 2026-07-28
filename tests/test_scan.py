from scan_motifs import scan_sequence, count_overlapping, reverse_complement, clean_sequence


def test_known_sequence_known_count():
    # One forward-strand SCB site, no MCB site, no line-break/whitespace issues.
    seq = "GGGG" + "CACGAAA" + "TTTT"
    result = scan_sequence(seq)
    assert result["scb_count"] == 1
    assert result["mcb_count"] == 0


def test_reverse_complement_case_original_code_would_miss():
    # ACGCGA does not appear on the forward strand at all -- only its reverse
    # complement, TCGCGT, does. A single-strand `sequence.count(site)` scan
    # (the original bug) reports mcb_count == 0 here. A correct both-strand
    # scan must report 1.
    site = "ACGCGA"
    rc = reverse_complement(site)
    assert rc == "TCGCGT"
    seq = "GGGG" + rc + "TTTT"

    assert site not in seq  # confirms the forward strand truly has no match
    result = scan_sequence(seq)
    assert result["mcb_count"] == 1
    assert result["scb_count"] == 0


def test_overlapping_matches_are_counted():
    # str.count("AAAA", "AA") == 2 (non-overlapping); the correct overlapping
    # count is 3.
    assert count_overlapping("AAAA", "AA") == 3
    assert "AAAA".count("AA") == 2


def test_whitespace_and_line_breaks_are_normalized():
    # A motif split across a line break / indentation, as it would appear in
    # a triple-quoted FASTA-style sequence, must still be detected.
    raw = """CACG
    AAA"""
    assert clean_sequence(raw) == "CACGAAA"
    result = scan_sequence(raw)
    assert result["scb_count"] == 1


def test_palindromic_mcb_site_self_detects_on_both_strands():
    # ACGCGT is its own reverse complement; a single instance should still
    # only be counted once per strand scan (not double-counted).
    assert reverse_complement("ACGCGT") == "ACGCGT"
    seq = "GGGG" + "ACGCGT" + "TTTT"
    result = scan_sequence(seq)
    assert result["mcb_count"] == 1
