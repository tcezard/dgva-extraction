"""Variant counts (ticket 27): records and variants per VCF, kind and type, and their sums over a run."""
import pytest

from dgva_extraction import variant_counts
from dgva_extraction.variant_counts import VariantCounter, combine, count_rows, read_counts, run_summary, write_counts
from factories import call, region


def test_a_variant_written_as_several_records_counts_once():
    counter = VariantCounter()
    counter.add(call('essv1'))
    counter.add(call('essv2', info={'EVENT': ['essv2']}))
    counter.add(call('essv2', vcf_id='essv2_2', info={'EVENT': ['essv2']}))
    counter.add(region('esv1', so_term='inversion'))
    assert counter.rows() == [('call', 'copy_number_loss', 3, 2), ('region', 'inversion', 1, 1)]


def write(tmp_path, name, study, assembly, category, per_vcf, all_vcfs):
    path = tmp_path / name
    write_counts(path, count_rows(study, assembly, category, per_vcf, all_vcfs))
    return str(path)


def counter_of(*records):
    counter = VariantCounter()
    for record in records:
        counter.add(record)
    return counter


def test_counts_files_round_trip_and_combine_per_study_assembly_study_and_run(tmp_path):
    calls = counter_of(call('essv1'), call('essv2', so_term='deletion'))
    first = write(tmp_path, 'a.variant_counts.tsv', 'estd1', 'GCA_1', 'submitted',
                  [('estd1_GCA_1.S1.calls.vcf', calls), ('estd1_GCA_1.S2.calls.vcf', counter_of(call('essv1')))],
                  calls)
    second = write(tmp_path, 'b.variant_counts.tsv', 'estd1', 'GCA_2', 'remapped', [('x.vcf', calls)], calls)
    third = write(tmp_path, 'c.variant_counts.tsv', 'estd2', 'GCA_1', 'submitted', [('y.vcf', calls)], calls)
    assert [row['vcf'] for row in read_counts(first)] == ['estd1_GCA_1.S1.calls.vcf'] * 2 + \
        ['estd1_GCA_1.S2.calls.vcf', 'all', 'all']
    rows = combine([first, second, third])
    table = {(row['level'], row['study'], row['assembly'], row['category'], row['type']): (row['records'],
                                                                                            row['variants'])
             for row in rows}
    # essv1 is in the VCFs of S1 and S2, and counts once.
    assert table[('study_assembly', 'estd1', 'GCA_1', 'submitted', 'copy_number_loss')] == (1, 1)
    assert table[('study', 'estd1', '', 'submitted', 'all')] == (2, 2)
    assert table[('study', 'estd1', '', 'remapped', 'all')] == (2, 2)
    assert table[('run', '', '', 'submitted', 'all')] == (4, 4)
    assert table[('run', '', '', 'submitted', 'deletion')] == (2, 2)
    # The run first, submitted before remapped, a kind's types before their total.
    assert [(row['level'], row['category'], row['type']) for row in rows[:6]] == [
        ('run', 'submitted', 'copy_number_loss'), ('run', 'submitted', 'deletion'), ('run', 'submitted', 'all'),
        ('run', 'remapped', 'copy_number_loss'), ('run', 'remapped', 'deletion'), ('run', 'remapped', 'all')]
    assert run_summary([row for row in rows if row['level'] == 'run']) == \
        'submitted calls: 4 variants in 4 records; remapped calls: 2 variants in 2 records'


def test_a_study_assembly_counted_twice_is_refused(tmp_path):
    calls = counter_of(call('essv1'))
    first = write(tmp_path, 'a.variant_counts.tsv', 'estd1', 'GCA_1', 'submitted', [('v.vcf', calls)], calls)
    copy = write(tmp_path, 'b.variant_counts.tsv', 'estd1', 'GCA_1', 'submitted', [('v.vcf', calls)], calls)
    with pytest.raises(ValueError, match='counted in two files'):
        combine([first, copy])


def test_other_files_are_not_read_as_counts(tmp_path):
    path = tmp_path / 'x.variant_counts.tsv'
    path.write_text('file\tcategory\tvalue\tcount\n')
    with pytest.raises(ValueError, match='not a variant counts file'):
        read_counts(str(path))


def test_count_files_are_found_under_each_directory(tmp_path):
    for name in ('extraction/estd1/a.variant_counts.tsv', 'remappings/estd1/b.remapped.variant_counts.tsv',
                 'extraction/estd1/a.stats.tsv'):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text('')
    assert [path[len(str(tmp_path)) + 1:] for path in variant_counts.find_count_files(
        [str(tmp_path / 'extraction'), str(tmp_path / 'remappings')])] == [
        'extraction/estd1/a.variant_counts.tsv', 'remappings/estd1/b.remapped.variant_counts.tsv']
