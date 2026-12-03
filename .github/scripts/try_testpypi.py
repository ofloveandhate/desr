'''
Install a version of desr from TestPyPI into a fresh environment, and run the tests of its
source distribution against it.

Usage: python .github/scripts/try_testpypi.py <version>

For step 3 of "Trying a version on TestPyPI" in RELEASING.md, after the publish workflow
has uploaded a development or pre-release version.

Only desr comes from TestPyPI.  Anyone can upload there, under any name a real package does
not hold, so its dependencies are not taken from it: they are read from the installed
package's own metadata, which is what a user's `pip install desr` would act on, and
installed from PyPI, along with pytest and matplotlib, which the tests need.  `pip check`
then confirms the requirements are met.

The source distribution is the one uploaded, fetched by the address TestPyPI gives and
checked against its SHA-256.  Its tests run from a directory with no `desr` in it, against
the installed package: every test it ships has to run from the archive alone.

Exits with the tests' status.
'''
import hashlib
import json
import os
import pathlib
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import venv

from packaging.requirements import Requirement

TESTPYPI = 'https://test.pypi.org/simple/'
TESTPYPI_JSON = 'https://test.pypi.org/pypi/desr/{}/json'

#: Needed by the tests, not by desr: see CLAUDE.md on why the tests require matplotlib.
TEST_REQUIREMENTS = ['pytest', 'matplotlib']

#: Prints the installed desr's declared requirements, as Requires-Dist lines, in JSON.
REQUIRES = 'import importlib.metadata, json; print(json.dumps(importlib.metadata.requires("desr")))'

#: Prints the installed desr's version and where it was imported from.
WHERE = 'import desr; print(desr.__version__); print(desr.__file__)'


def requirements_to_install(requires):
    '''
    The requirements a plain install acts on, from Requires-Dist lines: those whose marker,
    if any, holds here with no extra requested.

    >>> requirements_to_install(['sympy', 'numpy; python_version >= "3"', 'pytest; extra == "test"'])
    ['sympy', 'numpy']
    '''
    wanted = []
    for line in requires or []:
        requirement = Requirement(line)
        if requirement.marker is None or requirement.marker.evaluate({'extra': ''}):
            requirement.marker = None
            wanted.append(str(requirement))
    return wanted


def run(*command, cwd=None):
    ''' Run a command, echoing it, and raise if it fails. '''
    print('>', ' '.join(map(str, command)), flush=True)
    subprocess.run([str(part) for part in command], check=True, cwd=cwd)


def output(*command, cwd=None):
    ''' A command's printed output. '''
    return subprocess.run([str(part) for part in command], check=True, capture_output=True,
                          text=True, cwd=cwd).stdout


def fetch_sdist(version, directory):
    ''' The uploaded source distribution of `version`, checked against its SHA-256. '''
    with urllib.request.urlopen(TESTPYPI_JSON.format(version)) as response:
        release = json.load(response)
    (sdist,) = [entry for entry in release['urls'] if entry['packagetype'] == 'sdist']
    path = directory / sdist['filename']
    with urllib.request.urlopen(sdist['url']) as response:
        path.write_bytes(response.read())
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != sdist['digests']['sha256']:
        raise RuntimeError('{} does not match the SHA-256 TestPyPI gives'.format(path.name))
    return path


def try_version(version):
    with tempfile.TemporaryDirectory(prefix='try-desr-') as scratch:
        scratch = pathlib.Path(scratch)
        environment = scratch / 'environment'
        venv.create(environment, with_pip=True)
        python = environment / ('Scripts' if os.name == 'nt' else 'bin') / 'python'
        pip = [python, '-m', 'pip', '--disable-pip-version-check', '-q']

        run(*pip, 'install', '--no-deps', '--index-url', TESTPYPI, 'desr=={}'.format(version))
        # Everything that imports desr runs from the scratch directory: from a checkout, the
        # working directory comes first on the path, and its desr would be the one found.
        requirements = requirements_to_install(
            json.loads(output(python, '-c', REQUIRES, cwd=scratch)))
        print('desr requires:', ', '.join(requirements), flush=True)
        run(*pip, 'install', *requirements, *TEST_REQUIREMENTS)
        run(python, '-m', 'pip', 'check')

        installed_version, location = output(python, '-c', WHERE, cwd=scratch).split()
        if installed_version != version or environment not in pathlib.Path(location).parents:
            raise RuntimeError('desr {} from {} is not the version installed'.format(
                installed_version, location))

        unpacked = scratch / 'unpacked'
        unpacked.mkdir()
        with tarfile.open(fetch_sdist(version, scratch)) as archive:
            archive.extractall(unpacked, filter='data')
        (root,) = unpacked.iterdir()

        # From the scratch directory, and with the tests appended to the path rather than put
        # first, so `desr` is the installed one and not the archive's own source.
        tests = subprocess.run([str(python), '-m', 'pytest', '-q', '-p', 'no:cacheprovider',
                                '--import-mode=append', str(root / 'tests')], cwd=scratch)
        return tests.returncode


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__.split('\n\n')[1])
    sys.exit(try_version(sys.argv[1]))
