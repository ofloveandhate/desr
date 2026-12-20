'''
The design records in `docs/source/adr/` keep the form `docs/source/adr/index.rst` gives
them, and the tests they name exist.

A record is `NNNN-<slug>.rst`, titled `NNNN: <the decision>`, with the fields `Status` and
`Decided`, `Supersedes` when it supersedes a record, and `Amends` or `Amended by` when a
later record amends it.  Then come the sections Context,
Decision, Rejected, Consequences and Enforced by, in that order, and See also where there
is an explanation page.  A test is named as a literal, ``tests/<file>.py::<name>``, which
may run through a class (``::TestX::test_y``).

Each check is a function that returns the problems it finds, so it can be run on the
records there are (`TestTheRecords`) and on records made to have each problem
(`TestTheChecksFindProblems`), which shows the check can fail.

Left out of the source distribution (see `MANIFEST.in`): it reads `docs/`.
'''
import ast
import pathlib
import re
import tempfile
from unittest import TestCase

ROOT = pathlib.Path(__file__).resolve().parents[1]
DOCS = ROOT / 'docs' / 'source'
RECORDS = DOCS / 'adr'

SECTIONS = ('Context', 'Decision', 'Rejected', 'Consequences', 'Enforced by')
OPTIONAL_LAST_SECTION = 'See also'
FIELDS = ('Status', 'Decided', 'Supersedes', 'Amends', 'Amended by')

FILENAME = re.compile(r'^(\d{4})-[a-z0-9]+(?:-[a-z0-9]+)*\.rst$')
FIELD = re.compile(r'^:([A-Za-z ]+):\s*(.*)$')
DOC_TARGET = re.compile(r':doc:`(?:[^`<]*<)?([^`>]+)>?`')
DATE = re.compile(r'^\d{4}-\d{2}-\d{2}$')
NAMED_TEST = re.compile(r'``(tests/[\w/]+\.py)::([\w:]+)``')
LINK_TO_A_RECORD = re.compile(r'adr/\d{4}')


def headings(lines, underline):
    '''The titles in `lines` underlined with the character `underline`.'''
    return [lines[i].strip() for i in range(len(lines) - 1)
            if lines[i].strip()
            and set(lines[i + 1].rstrip()) == {underline}
            and len(lines[i + 1].rstrip()) >= len(lines[i].rstrip())]


def fields_of(lines):
    '''The fields before a record's first section, by name.'''
    fields = {}
    for line in lines:
        if set(line.rstrip()) == {'-'}:
            break
        match = FIELD.match(line)
        if match:
            fields[match.group(1)] = match.group(2).strip()
    return fields


def number_of(target):
    '''The number of the record a `:doc:` target names, or None.'''
    match = re.match(r'^(\d{4})-', pathlib.PurePosixPath(target).name)
    return match.group(1) if match else None


def names_a_test(root, filename, name):
    '''Whether `root/filename` defines `name`, a function or `Class::method`.'''
    path = root / filename
    if not path.is_file():
        return False
    scope = ast.parse(path.read_text()).body
    for part in name.split('::'):
        found = [node for node in scope
                 if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
                 and node.name == part]
        if not found:
            return False
        scope = found[0].body
    return True


def record_problems(path, root=ROOT):
    '''What is wrong with the form of the record at `path`; tests are looked up in `root`.'''
    problems = []
    name = path.name
    match = FILENAME.match(name)
    if not match:
        return [f'{name}: not named NNNN-<lowercase-words>.rst']
    number = match.group(1)
    lines = path.read_text().splitlines()

    titles = headings(lines, '=')
    if len(titles) != 1 or not titles[0].startswith(f'{number}: '):
        problems.append(f'{name}: one title, beginning "{number}: ", wanted; found {titles}')

    fields = fields_of(lines)
    for field in fields:
        if field not in FIELDS:
            problems.append(f'{name}: unknown field {field!r}')
    status = fields.get('Status')
    if status is None:
        problems.append(f'{name}: no Status')
    elif status not in ('Accepted', 'Withdrawn') and not (
            status.startswith('Superseded by ') and DOC_TARGET.search(status)):
        problems.append(f'{name}: Status {status!r} is not Accepted, Withdrawn, '
                        'or Superseded by a :doc: link to a record')
    decided = fields.get('Decided')
    if decided is None:
        problems.append(f'{name}: no Decided')
    elif decided != 'Reconstructed' and not DATE.match(decided):
        problems.append(f'{name}: Decided {decided!r} is neither a date nor Reconstructed')
    for field in ('Supersedes', 'Amends', 'Amended by'):
        if field in fields and not DOC_TARGET.search(fields[field]):
            problems.append(f'{name}: {field} names no record with a :doc: link')

    sections = tuple(headings(lines, '-'))
    if sections not in (SECTIONS, SECTIONS + (OPTIONAL_LAST_SECTION,)):
        problems.append(f'{name}: sections {sections}, wanted {SECTIONS}, '
                        f'then optionally {OPTIONAL_LAST_SECTION!r}')

    for filename, test in NAMED_TEST.findall('\n'.join(lines)):
        if not names_a_test(root, filename, test):
            problems.append(f'{name}: {filename}::{test} does not exist')
    return problems


def collection_problems(paths):
    '''What is wrong between the records: repeated numbers, one-sided supersession.'''
    problems = []
    by_number = {}
    for path in paths:
        match = FILENAME.match(path.name)
        if not match:
            continue
        number = match.group(1)
        if number in by_number:
            problems.append(f'{path.name} and {by_number[number].name} share {number}')
        by_number[number] = path
    fields = {number: fields_of(path.read_text().splitlines())
              for number, path in by_number.items()}

    for number, own in fields.items():
        for later in map(number_of, DOC_TARGET.findall(own.get('Status', ''))):
            back = map(number_of, DOC_TARGET.findall(fields.get(later, {}).get('Supersedes', '')))
            if later not in fields or number not in back:
                problems.append(f'{number} is superseded by {later}, '
                                f'which does not say it supersedes {number}')
        for earlier in map(number_of, DOC_TARGET.findall(own.get('Supersedes', ''))):
            back = map(number_of, DOC_TARGET.findall(fields.get(earlier, {}).get('Status', '')))
            if earlier not in fields or number not in back:
                problems.append(f'{number} supersedes {earlier}, '
                                f'whose Status does not say Superseded by {number}')
        for earlier in map(number_of, DOC_TARGET.findall(own.get('Amends', ''))):
            back = map(number_of, DOC_TARGET.findall(fields.get(earlier, {}).get('Amended by', '')))
            if earlier not in fields or number not in back:
                problems.append(f'{number} amends {earlier}, '
                                f'which does not say Amended by {number}')
        for later in map(number_of, DOC_TARGET.findall(own.get('Amended by', ''))):
            back = map(number_of, DOC_TARGET.findall(fields.get(later, {}).get('Amends', '')))
            if later not in fields or number not in back:
                problems.append(f'{number} is amended by {later}, '
                                f'which does not say it amends {number}')
    return problems


def pages_linking_to_records(docs):
    '''Pages outside `docs/adr/` that link to a record: a reader of the docs wants the
    library as it is, and the records are its history.'''
    return [str(page.relative_to(docs)) for page in sorted(docs.rglob('*.rst'))
            if 'adr' not in page.relative_to(docs).parts[:1]
            and LINK_TO_A_RECORD.search(page.read_text())]


ACCEPTED = 'Accepted'
NOT_ACCEPTED = 'Superseded or withdrawn'
INDEX_ENTRY = re.compile(r'^\s+(\d{4}-[a-z0-9]+(?:-[a-z0-9]+)*)\s*$')


def index_problems(index, paths):
    '''What is wrong with the index's two lists: a record listed under the wrong one, or
    not at all, or twice; an entry that is no record; a list out of number order.  An
    Accepted record is listed under "Accepted", and a superseded or withdrawn one under the
    other.'''
    lines = index.read_text().splitlines()
    lists, current = {}, None
    for i, line in enumerate(lines):
        if line.strip() and i + 1 < len(lines) and set(lines[i + 1].rstrip()) == {'-'} \
                and len(lines[i + 1].rstrip()) >= len(line.rstrip()):
            current = line.strip()
            lists[current] = []
            continue
        match = INDEX_ENTRY.match(line)
        if match and current is not None:
            lists[current].append(match.group(1))

    problems = []
    for heading in (ACCEPTED, NOT_ACCEPTED):
        if heading not in lists:
            problems.append(f'the index has no list "{heading}"')
        elif lists[heading] != sorted(lists[heading]):
            problems.append(f'"{heading}" is not in number order')

    where = {}
    for heading, entries in lists.items():
        for entry in entries:
            where.setdefault(entry, []).append(heading)
    for path in paths:
        status = fields_of(path.read_text().splitlines()).get('Status', '')
        wanted = ACCEPTED if status == 'Accepted' else NOT_ACCEPTED
        found = where.pop(path.stem, [])
        if found != [wanted]:
            problems.append(f'{path.stem} is listed under {found or "no list"}; '
                            f'its status puts it under "{wanted}"')
    for entry in where:
        problems.append(f'the index lists {entry}, which is not a record')
    return problems


def the_records():
    return sorted(path for path in RECORDS.glob('*.rst') if path.name != 'index.rst')


class TestTheRecords(TestCase):

    def test_each_record_has_its_form_and_names_tests_that_exist(self):
        self.assertEqual([], [problem for path in the_records()
                              for problem in record_problems(path)])

    def test_supersession_is_recorded_on_both_records(self):
        self.assertEqual([], collection_problems(the_records()))

    def test_no_page_outside_the_records_links_to_one(self):
        self.assertEqual([], pages_linking_to_records(DOCS))

    def test_the_index_lists_each_record_under_its_status(self):
        self.assertEqual([], index_problems(RECORDS / 'index.rst', the_records()))


def a_record(number='0002', title='A record states its decision', status='Accepted',
             decided='2026-12-18', supersedes=None, amends=None, amended_by=None,
             sections=SECTIONS, tests=('tests/test_example.py::TestExample::test_one',)):
    '''The text of a record, well formed unless an argument makes it otherwise.'''
    heading = f'{number}: {title}'
    lines = [heading, '=' * len(heading), '']
    if status is not None:
        lines.append(f':Status: {status}')
    if decided is not None:
        lines.append(f':Decided: {decided}')
    if supersedes is not None:
        lines.append(f':Supersedes: {supersedes}')
    if amends is not None:
        lines.append(f':Amends: {amends}')
    if amended_by is not None:
        lines.append(f':Amended by: {amended_by}')
    for section in sections:
        lines += ['', section, '-' * len(section), '', 'Text.']
        if section == 'Enforced by':
            lines += [''] + [f'- ``{test}``' for test in tests]
    return '\n'.join(lines) + '\n'


class TestTheChecksFindProblems(TestCase):

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.root = pathlib.Path(self.directory.name)
        (self.root / 'tests').mkdir()
        (self.root / 'tests' / 'test_example.py').write_text(
            'class TestExample:\n    def test_one(self):\n        pass\n\n'
            'def test_two():\n    pass\n')
        self.records = self.root / 'adr'
        self.records.mkdir()

    def tearDown(self):
        self.directory.cleanup()

    def write(self, filename, text):
        path = self.records / filename
        path.write_text(text)
        return path

    def problems(self, text, filename='0002-a-record-states-its-decision.rst'):
        return record_problems(self.write(filename, text), self.root)

    def test_a_well_formed_record_has_no_problems(self):
        self.assertEqual([], self.problems(a_record()))
        self.assertEqual([], self.problems(a_record(
            decided='Reconstructed', sections=SECTIONS + ('See also',),
            tests=('tests/test_example.py::test_two',))))

    def test_a_filename_without_a_number(self):
        self.assertTrue(self.problems(a_record(), filename='a-record.rst'))

    def test_a_title_whose_number_is_not_the_filenames(self):
        self.assertTrue(self.problems(a_record(number='0003')))

    def test_a_missing_or_unknown_status(self):
        self.assertTrue(self.problems(a_record(status=None)))
        self.assertTrue(self.problems(a_record(status='Proposed')))
        self.assertTrue(self.problems(a_record(status='Superseded by 0005')))

    def test_a_missing_or_malformed_decision_date(self):
        self.assertTrue(self.problems(a_record(decided=None)))
        self.assertTrue(self.problems(a_record(decided='December 2026')))

    def test_a_missing_section(self):
        self.assertTrue(self.problems(a_record(
            sections=('Context', 'Decision', 'Consequences', 'Enforced by'))))

    def test_sections_out_of_order(self):
        self.assertTrue(self.problems(a_record(
            sections=('Context', 'Rejected', 'Decision', 'Consequences', 'Enforced by'))))

    def test_a_test_that_does_not_exist(self):
        for test in ('tests/test_example.py::test_three',
                     'tests/test_example.py::TestExample::test_two',
                     'tests/test_missing.py::test_one'):
            with self.subTest(test=test):
                self.assertTrue(self.problems(a_record(tests=(test,))))

    def test_supersession_stated_on_one_record_only(self):
        earlier = self.write('0001-an-earlier-decision.rst', a_record(
            number='0001', title='An earlier decision',
            status='Superseded by :doc:`0002-a-record-states-its-decision`'))
        later = self.write('0002-a-record-states-its-decision.rst', a_record())
        self.assertTrue(collection_problems([earlier, later]))

        later.write_text(a_record(supersedes=':doc:`0001-an-earlier-decision`'))
        self.assertEqual([], collection_problems([earlier, later]))

        earlier.write_text(a_record(number='0001', title='An earlier decision'))
        self.assertTrue(collection_problems([earlier, later]))

    def test_an_amendment_names_no_record(self):
        self.assertTrue(self.problems(a_record(amends='0001')))
        self.assertTrue(self.problems(a_record(amended_by='0003')))

    def test_an_amendment_stated_on_one_record_only(self):
        earlier = self.write('0001-an-earlier-decision.rst', a_record(
            number='0001', title='An earlier decision',
            amended_by=':doc:`0002-a-record-states-its-decision`'))
        later = self.write('0002-a-record-states-its-decision.rst', a_record())
        self.assertTrue(collection_problems([earlier, later]))

        later.write_text(a_record(amends=':doc:`0001-an-earlier-decision`'))
        self.assertEqual([], collection_problems([earlier, later]))

        earlier.write_text(a_record(number='0001', title='An earlier decision'))
        self.assertTrue(collection_problems([earlier, later]))

    def test_two_records_with_one_number(self):
        paths = [self.write('0002-one.rst', a_record()), self.write('0002-two.rst', a_record())]
        self.assertTrue(collection_problems(paths))

    def an_index(self, accepted, not_accepted):
        def a_list(heading, entries):
            return [heading, '-' * len(heading), '', '.. toctree::', '   :maxdepth: 1', ''] \
                + ['   ' + entry for entry in entries] + ['']
        index = self.records / 'index.rst'
        index.write_text('\n'.join(['Design decisions', '================', '',
                                    'Context', '   The problem.', '']
                                   + a_list(ACCEPTED, accepted)
                                   + a_list(NOT_ACCEPTED, not_accepted)))
        return index

    def two_records(self):
        return [self.write('0001-an-earlier-decision.rst', a_record(
                    number='0001', title='An earlier decision',
                    status='Superseded by :doc:`0002-a-record-states-its-decision`')),
                self.write('0002-a-record-states-its-decision.rst', a_record(
                    supersedes=':doc:`0001-an-earlier-decision`'))]

    def test_an_index_listing_each_record_under_its_status(self):
        paths = self.two_records()
        index = self.an_index(['0002-a-record-states-its-decision'], ['0001-an-earlier-decision'])
        self.assertEqual([], index_problems(index, paths))

    def test_an_index_listing_a_record_under_the_wrong_status(self):
        paths = self.two_records()
        index = self.an_index(['0001-an-earlier-decision', '0002-a-record-states-its-decision'], [])
        self.assertTrue(index_problems(index, paths))

    def test_an_index_missing_a_record_or_listing_one_twice(self):
        paths = self.two_records()
        for accepted in ([], ['0002-a-record-states-its-decision'] * 2):
            with self.subTest(accepted=accepted):
                index = self.an_index(accepted, ['0001-an-earlier-decision'])
                self.assertTrue(index_problems(index, paths))

    def test_an_index_listing_something_that_is_not_a_record(self):
        paths = self.two_records()
        index = self.an_index(['0002-a-record-states-its-decision', '0003-no-such-record'],
                              ['0001-an-earlier-decision'])
        self.assertTrue(index_problems(index, paths))

    def test_an_index_list_out_of_number_order(self):
        paths = self.two_records() + [self.write('0003-a-third.rst', a_record(
            number='0003', title='A third'))]
        index = self.an_index(['0003-a-third', '0002-a-record-states-its-decision'],
                              ['0001-an-earlier-decision'])
        self.assertTrue(index_problems(index, paths))

    def test_a_page_outside_the_records_linking_to_one(self):
        (self.root / 'explanations').mkdir()
        page = self.root / 'explanations' / 'names.rst'
        page.write_text('Names\n=====\n\nSee :doc:`/adr/0002-a-record-states-its-decision`.\n')
        self.assertEqual(['explanations/names.rst'], pages_linking_to_records(self.root))
        page.write_text('Names\n=====\n\nText.\n')
        self.assertEqual([], pages_linking_to_records(self.root))
