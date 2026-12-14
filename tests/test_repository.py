'''
The repository's own tooling, which the package does not ship: where the version is
written, and the two scripts `.github/workflows/publish.yml` runs.

These read files outside `desr/` and `tests/` -- `setup.py`, `docs/source/conf.py`,
`.github/scripts/`, `CHANGELOG.md` -- so this file is left out of the source
distribution (see `MANIFEST.in`), whose tests must run from the unpacked archive alone.

`release_index.py`: a pushed tag publishes only if it is the version, a pre-release
goes to TestPyPI, never to PyPI, and a final version is published only from a commit on
`main`.  `changelog_section.py`: a GitHub release's notes are its
version's section of CHANGELOG.md, and there is one.
'''
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
from unittest import TestCase

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / '.github' / 'scripts'))

from changelog_section import changelog_section              # noqa: E402
from release_index import package_version, release_index    # noqa: E402
from try_testpypi import requirements_to_install            # noqa: E402

import desr    # noqa: E402


class TestTheVersion(TestCase):

    def test_the_version_is_written_in_exactly_one_place(self):
        '''
        `desr.__version__` is the source; `setup.py` parses it and `docs/source/conf.py`
        imports it.  They had drifted before this -- setup.py said 1.1.0 while the docs
        said version 1, release 0 -- so the agreement is asserted rather than trusted.
        '''
        import ast
        import pathlib
        import re

        root = pathlib.Path(__file__).parent.parent
        self.assertRegex(desr.__version__, r'^\d+\.\d+')

        # setup.py must read it from the package, not carry its own literal.
        setup_source = (root / 'setup.py').read_text()
        self.assertIn('read_version()', setup_source)
        self.assertNotRegex(setup_source, r"version\s*=\s*['\"]\d")

        # And the parse setup.py performs must agree with the imported value.
        tree = ast.parse((root / 'desr' / '__init__.py').read_text())
        parsed = next(ast.literal_eval(node.value)
                      for node in tree.body if isinstance(node, ast.Assign)
                      for target in node.targets
                      if getattr(target, 'id', None) == '__version__')
        self.assertEqual(desr.__version__, parsed)

        # conf.py must derive both of its strings from the package.
        conf_source = (root / 'docs' / 'source' / 'conf.py').read_text()
        self.assertIn('_desr.__version__', conf_source)
        self.assertNotRegex(conf_source, r"^release\s*=\s*u?['\"]\d", )
        self.assertFalse(re.search(r"^version\s*=\s*u?['\"]\d", conf_source,
                                   flags=re.MULTILINE))


class TestReleaseIndex(TestCase):

    def test_a_final_version_goes_to_pypi(self):
        self.assertEqual('pypi', release_index('v3.0.0', '3.0.0'))
        self.assertEqual('pypi', release_index('v3.0.1.post1', '3.0.1.post1'))

    def test_a_pre_release_or_development_version_goes_to_testpypi(self):
        for version in ('3.0.0.dev1', '3.0.0a1', '3.0.0b2', '3.0.0rc1', '3.1.0.dev0'):
            with self.subTest(version=version):
                self.assertEqual('testpypi', release_index('v' + version, version))

    def test_a_tag_that_is_not_the_version_publishes_nothing(self):
        for tag, version in (('v3.0.1', '3.0.0'), ('v3.0.0', '3.0.0.dev1'),
                             ('3.0.0', '3.0.0'), ('v3.0', '3.0.0'),
                             ('v3.0.0.dev01', '3.0.0.dev1'), ('vnext', '3.0.0')):
            with self.subTest(tag=tag, version=version):
                with self.assertRaises(ValueError):
                    release_index(tag, version)

    def test_the_version_it_reads_is_the_packages(self):
        self.assertEqual(desr.__version__, package_version())


class TestAFinalVersionIsPublishedFromMain(TestCase):
    '''
    `main` takes a change only by pull request, with every check passed.  A final version
    is published only from a commit `main` contains, so whatever reaches PyPI has been
    through that.  A development version is tried from the branch being released.

    The workflow's checkout is a clone, so each test makes a repository and a clone of it,
    puts the clone at a commit as a pushed tag would, and runs the script the workflow
    runs.  The repository has `main`, and a branch `release/9.9` with two commits `main`
    lacks: `9.9.9.dev1`, then `9.9.9`.
    '''

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.upstream = pathlib.Path(directory.name) / 'upstream'
        self.clone = pathlib.Path(directory.name) / 'clone'

        # No configuration but git's own, and an identity, so the commits can be made on
        # any machine and nothing of the machine's reaches them.
        self.environment = {name: value for name, value in os.environ.items()
                            if not name.startswith('GIT_')}
        self.environment.update(
            GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM='1',
            GIT_AUTHOR_NAME='desr tests', GIT_AUTHOR_EMAIL='tests@desr.invalid',
            GIT_COMMITTER_NAME='desr tests', GIT_COMMITTER_EMAIL='tests@desr.invalid')

        scripts = self.upstream / '.github' / 'scripts'
        scripts.mkdir(parents=True)
        shutil.copy(ROOT / '.github' / 'scripts' / 'release_index.py', scripts)
        (self.upstream / 'desr').mkdir()
        self.git(self.upstream, 'init', '--quiet', '--initial-branch', 'main')
        self.commit_version('9.9.9.dev0')
        self.git(self.upstream, 'switch', '--quiet', '--create', 'release/9.9')
        self.development = self.commit_version('9.9.9.dev1')
        self.final = self.commit_version('9.9.9')
        self.git(self.upstream, 'switch', '--quiet', 'main')
        self.git(self.upstream.parent, 'clone', '--quiet', str(self.upstream), str(self.clone))

    def git(self, where, *arguments):
        done = subprocess.run(['git', '-C', str(where)] + list(arguments), check=True,
                              capture_output=True, text=True, env=self.environment)
        return done.stdout.strip()

    def commit_version(self, version):
        ''' Commit `version` as the package's, on upstream's current branch. '''
        (self.upstream / 'desr' / '__init__.py').write_text(
            '__version__ = {!r}\n'.format(version))
        self.git(self.upstream, 'add', '--all')
        self.git(self.upstream, 'commit', '--quiet', '--message', version)
        return self.git(self.upstream, 'rev-parse', 'HEAD')

    def merge_the_release(self):
        ''' What merging the pull request does: `main` gains the branch's commits. '''
        self.git(self.upstream, 'merge', '--quiet', '--no-ff', '--message', 'merge',
                 'release/9.9')
        self.git(self.clone, 'fetch', '--quiet')

    def publish(self, commit, tag):
        ''' Run the workflow's script in the clone, checked out at `commit`. '''
        self.git(self.clone, 'checkout', '--quiet', '--detach', commit)
        return subprocess.run(
            [sys.executable, str(self.clone / '.github' / 'scripts' / 'release_index.py'), tag],
            capture_output=True, text=True, env=self.environment)

    def assert_refused(self, ran):
        self.assertNotEqual(0, ran.returncode)
        self.assertNotIn('index=', ran.stdout)
        self.assertIn('not publishing', ran.stderr)
        self.assertIn('main', ran.stderr)

    def test_a_development_version_is_tried_from_the_branch(self):
        ran = self.publish(self.development, 'v9.9.9.dev1')
        self.assertEqual((0, 'index=testpypi\n'), (ran.returncode, ran.stdout), ran.stderr)

    def test_a_final_version_on_a_commit_main_lacks_publishes_nothing(self):
        self.assert_refused(self.publish(self.final, 'v9.9.9'))

    def test_the_same_commit_publishes_once_main_contains_it(self):
        self.merge_the_release()
        ran = self.publish(self.final, 'v9.9.9')
        self.assertEqual((0, 'index=pypi\n'), (ran.returncode, ran.stdout), ran.stderr)

    def test_main_may_have_moved_on_since(self):
        # The condition is that main contains the commit, not that the commit is its tip.
        self.merge_the_release()
        tip = self.git(self.upstream, 'rev-parse', 'main')
        ran = self.publish(tip, 'v9.9.9')
        self.assertEqual((0, 'index=pypi\n'), (ran.returncode, ran.stdout), ran.stderr)

        (self.upstream / 'later').write_text('later\n')
        self.git(self.upstream, 'add', '--all')
        self.git(self.upstream, 'commit', '--quiet', '--message', 'later')
        self.git(self.clone, 'fetch', '--quiet')
        ran = self.publish(tip, 'v9.9.9')
        self.assertEqual((0, 'index=pypi\n'), (ran.returncode, ran.stdout), ran.stderr)

    def test_a_checkout_that_cannot_tell_publishes_nothing(self):
        # A checkout without main, which is what the checkout action fetches for a tag
        # unless it is asked for the history: the commit is on main, and nothing here can
        # show it.  A development version is refused there too, though it need not be on
        # main, so that trying one on TestPyPI finds this out before the final version does.
        self.merge_the_release()
        self.git(self.clone, 'update-ref', '-d', 'refs/remotes/origin/main')
        self.assert_refused(self.publish(self.final, 'v9.9.9'))
        self.assert_refused(self.publish(self.development, 'v9.9.9.dev1'))

    def test_the_workflow_checks_out_the_history(self):
        # The job that runs the script, and so has to hold main: without the history
        # every final version would be refused, on the day of a release.
        workflow = (ROOT / '.github' / 'workflows' / 'publish.yml').read_text(encoding='utf-8')
        build = workflow.split('\n  build:\n')[1].split('\n  testpypi:\n')[0]
        self.assertIn('release_index.py', build)
        self.assertIn('fetch-depth: 0', build)


class TestChangelogSection(TestCase):
    '''The notes of a GitHub release are the version's section of CHANGELOG.md.'''

    TEXT = '''# Changelog

Intro.

## 3.1.0

### Added

  - a thing

## 3.0.0

Scaling symmetry reduction.

### Reductions

  - another thing
'''

    def test_the_section_runs_to_the_next_version(self):
        self.assertEqual('### Added\n\n  - a thing\n',
                         changelog_section('3.1.0', self.TEXT))

    def test_the_last_section_runs_to_the_end(self):
        self.assertEqual('Scaling symmetry reduction.\n\n### Reductions\n\n  - another thing\n',
                         changelog_section('3.0.0', self.TEXT))

    def test_a_missing_or_empty_section_is_refused(self):
        with self.assertRaises(ValueError):
            changelog_section('2.9.9', self.TEXT)
        with self.assertRaises(ValueError):
            changelog_section('3.0.0', '## 3.0.0\n\n## 2.0.0\n\nold\n')
        # A heading that merely starts with the version is a different version.
        with self.assertRaises(ValueError):
            changelog_section('3.0', self.TEXT)

    def test_the_version_being_released_has_its_section(self):
        # Whatever __version__ is, its final version has notes waiting in CHANGELOG.md.
        from packaging.version import Version
        changelog = (pathlib.Path(__file__).resolve().parents[1] / 'CHANGELOG.md').read_text(
            encoding='utf-8')
        self.assertTrue(changelog_section(Version(desr.__version__).base_version, changelog))


class TestTryingAVersion(TestCase):
    '''
    `try_testpypi.py` installs desr's requirements from PyPI as a plain `pip install desr`
    would act on them, read from the package's own metadata: what an extra asks for is
    left out, and an environment marker is honoured.
    '''

    def test_a_plain_requirement_is_kept(self):
        self.assertEqual(['sympy', 'python-flint>=0.7'],
                         requirements_to_install(['sympy', 'python-flint>=0.7']))

    def test_an_extra_is_left_out(self):
        self.assertEqual(['sympy'], requirements_to_install(['sympy', 'pytest; extra == "test"']))

    def test_a_marker_that_holds_is_kept_without_it_and_one_that_does_not_is_left_out(self):
        self.assertEqual(['numpy'], requirements_to_install([
            'numpy; python_version >= "3"', 'oldthing; python_version < "3"']))

    def test_no_requirements_is_none(self):
        self.assertEqual([], requirements_to_install(None))
