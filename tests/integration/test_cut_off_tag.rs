//! Commands that change tags, on a BAM whose read has a broken tag.
//!
//! The commands must stop and name the read and the tag. Going on would write a corrupt
//! record, or lose the broken tag and any after it, in output that looks complete.

use crate::helpers::bam_generator::{create_minimal_header, create_test_reference};
use crate::helpers::cutover::{current_bin, run_in};
use crate::helpers::merge_fixtures::{read_raw, write_raw_bam};
use fgumi_raw_bam::{
    RawRecordView, SamBuilder, SamTag, aux_data_slice, find_string_tag, flags, testutil,
};
use rstest::rstest;
use std::path::Path;
use tempfile::TempDir;

/// One end of a proper pair, its raw aux block ending in `tail`.
fn read(name: &[u8], first: bool, pos: i32, mate_pos: i32, tail: &[u8]) -> Vec<u8> {
    let (end, strand) = if first {
        (flags::FIRST_SEGMENT, flags::MATE_REVERSE)
    } else {
        (flags::LAST_SEGMENT, flags::REVERSE)
    };
    let mut b = SamBuilder::new();
    b.read_name(name)
        .flags(flags::PAIRED | flags::PROPER_PAIR | end | strand)
        .ref_id(0)
        .pos(pos)
        .mapq(60)
        .cigar_ops(&[testutil::encode_op(0, 10)])
        .sequence(b"ACGTACGTAC")
        .qualities(&[30; 10])
        .mate_ref_id(0)
        .mate_pos(mate_pos)
        .template_length(if first { 110 } else { -110 })
        .add_string_tag(SamTag::RX, b"ACGT")
        .add_string_tag(SamTag::MC, b"10M")
        .add_int_tag(SamTag::MQ, 60);
    let mut record = b.build().into_inner();
    record.extend_from_slice(tail);
    record
}

/// Runs `command` on two pairs, the first read of `q1` carrying `tail`.
fn run(command: &str, dir: &Path, tail: &[u8]) -> std::process::Output {
    let records = [
        read(b"q1", true, 100, 200, tail),
        read(b"q1", false, 200, 100, b""),
        read(b"q2", true, 500, 600, b""),
        read(b"q2", false, 600, 500, b""),
    ];
    write_raw_bam(&dir.join("in.bam"), &create_minimal_header("chr1", 10_000), &records);
    run_in(
        &current_bin(),
        dir,
        &[command, "--input", "in.bam", "--output", "out.bam", "--strategy", "identity"],
        &[],
    )
}

/// A read whose last tag is cut off fails the command with the read and the tag, whether
/// the tag is the `MI` being replaced or another one a new `MI` would be written after.
#[rstest]
#[case::integer_mi(b"MIi\x01\x02", "MI")]
#[case::string_mi(b"MIZ12", "MI")]
#[case::other_tag(b"XXi\x01\x02", "XX")]
fn test_cut_off_tag_fails_the_command(
    #[case] tail: &[u8],
    #[case] tag: &str,
    #[values("group", "dedup")] command: &str,
) {
    let dir = TempDir::new().expect("tempdir");

    let output = run(command, dir.path(), tail);

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{command} must fail:\n{stderr}");
    let expected = format!(
        "Read 'q1': the {tag} tag is cut off at the end of the record. The input BAM is corrupt."
    );
    assert!(stderr.contains(&expected), "expected {expected:?} in:\n{stderr}");
    assert!(!stderr.contains("panicked"), "{command} must not panic:\n{stderr}");
}

/// A complete integer `MI` is not broken: it is replaced with the string molecule ID.
#[rstest]
fn test_complete_integer_mi_is_replaced(#[values("group", "dedup")] command: &str) {
    let dir = TempDir::new().expect("tempdir");
    let tail = [b"MIi", &100_000i32.to_le_bytes()[..]].concat();

    let output = run(command, dir.path(), &tail);

    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let (_, records) = read_raw(&dir.path().join("out.bam"));
    let mi_of = |name: &[u8], end: u16| -> &[u8] {
        let found: Vec<_> = records
            .iter()
            .filter(|r| fgumi_raw_bam::read_name(r) == name)
            .filter(|r| RawRecordView::new(r).flags() & end != 0)
            .collect();
        assert_eq!(found.len(), 1, "one record per end of {}", String::from_utf8_lossy(name));
        find_string_tag(aux_data_slice(found[0]), SamTag::MI).expect("a string MI")
    };
    assert_eq!(records.len(), 4);
    let (q1, q2) = (mi_of(b"q1", flags::FIRST_SEGMENT), mi_of(b"q2", flags::FIRST_SEGMENT));
    assert_eq!(q1, mi_of(b"q1", flags::LAST_SEGMENT), "both q1 mates share an MI");
    assert_eq!(q2, mi_of(b"q2", flags::LAST_SEGMENT), "both q2 mates share an MI");
    assert_ne!(q1, q2);
}

/// Asserts that `output` is a failure naming the cut-off `XX` tag of read `q1`.
fn assert_stopped_on_cut_off_xx(output: &std::process::Output) {
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "the command must fail:\n{stderr}");
    let expected =
        "Read 'q1': the XX tag is cut off at the end of the record. The input BAM is corrupt.";
    assert!(stderr.contains(expected), "expected {expected:?} in:\n{stderr}");
    assert!(!stderr.contains("panicked"), "the command must not panic:\n{stderr}");
}

/// An unmapped read of `q1`, its raw aux block ending in `tail`. `depth` is its consensus
/// depth (`cD`).
fn unmapped_read(flag: u16, depth: i32, tail: &[u8]) -> Vec<u8> {
    let mut b = SamBuilder::new();
    b.read_name(b"q1")
        .flags(flags::UNMAPPED | flag)
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .add_string_tag(SamTag::RX, b"ACGT")
        .add_int_tag(SamTag::CD, depth)
        .add_float_tag(SamTag::CE, 0.0)
        .add_array_i16(SamTag::CD_BASES, &[10; 4])
        .add_array_i16(SamTag::CE_BASES, &[0; 4]);
    let mut record = b.build().into_inner();
    record.extend_from_slice(tail);
    record
}

/// `filter` checks every record it reads, with no reference (so no alignment tags are
/// regenerated), whether it evaluates the record or rejects it with its template.
#[rstest]
#[case::evaluated(true, false)]
#[case::evaluated_alone(false, false)]
#[case::rejected_with_its_template(true, true)]
fn test_filter_stops_on_a_cut_off_tag(
    #[case] by_template: bool,
    #[case] r1_fails: bool,
    #[values("true", "false")] reverse_tags: &str,
) {
    let dir = TempDir::new().expect("tempdir");
    let paired = flags::PAIRED | flags::MATE_UNMAPPED;
    let r1_depth = if r1_fails { 1 } else { 10 };
    let records = [
        unmapped_read(paired | flags::FIRST_SEGMENT, r1_depth, b""),
        unmapped_read(paired | flags::LAST_SEGMENT | flags::REVERSE, 10, b"XXi\x01\x02"),
    ];
    write_raw_bam(&dir.path().join("in.bam"), &create_minimal_header("chr1", 10_000), &records);

    let output = run_in(
        &current_bin(),
        dir.path(),
        &[
            "filter",
            "--input",
            "in.bam",
            "--output",
            "out.bam",
            "--rejects",
            "rejects.bam",
            "--min-reads",
            "3",
            "--filter-by-template",
            if by_template { "true" } else { "false" },
            "--reverse-per-base-tags",
            reverse_tags,
        ],
        &[],
    );

    assert_stopped_on_cut_off_xx(&output);
}

/// `zipper` checks the unmapped reads too, whether or not the aligner returned them.
#[rstest]
#[case::with_a_mapped_match(true)]
#[case::without_a_mapped_match(false)]
fn test_zipper_stops_on_a_cut_off_tag_in_the_unmapped_bam(#[case] matched: bool) {
    let dir = TempDir::new().expect("tempdir");
    let header = create_minimal_header("chr1", 10_000);
    create_test_reference(dir.path());
    write_raw_bam(
        &dir.path().join("unmapped.bam"),
        &header,
        &[unmapped_read(0, 10, b"XXi\x01\x02")],
    );
    let mapped = SamBuilder::new()
        .read_name(b"q1")
        .ref_id(0)
        .pos(100)
        .mapq(60)
        .cigar_ops(&[testutil::encode_op(0, 4)])
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .build()
        .into_inner();
    let mapped = if matched { vec![mapped] } else { Vec::new() };
    write_raw_bam(&dir.path().join("mapped.bam"), &header, &mapped);

    let output = run_in(
        &current_bin(),
        dir.path(),
        &[
            "zipper",
            "--input",
            "mapped.bam",
            "--unmapped",
            "unmapped.bam",
            "--reference",
            "ref.fa",
            "--output",
            "out.bam",
        ],
        &[],
    );

    assert_stopped_on_cut_off_xx(&output);
}
