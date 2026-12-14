'''
Which index a pushed tag publishes to, after checking that the tag is the version.

Usage: python .github/scripts/release_index.py <tag>

Prints `index=testpypi` or `index=pypi`, for `$GITHUB_OUTPUT`.  A pre-release or
development version (`3.0.0.dev1`, `3.0.0rc1`) goes to TestPyPI, where it can be looked
at and installed before anything is published for real.  A final version goes to PyPI.

Exits with an error, and publishes nothing, if the tag is not `v` followed by exactly the
version written in `desr/__init__.py`.  A version number on PyPI can be used once, so a
tag that disagrees with the package would spend a number on the wrong build.

Exits the same way if the version is final and the commit checked out is not on `main`.
`main` takes a change only by pull request, with every check passed, so a final version
comes from there; a development version is tried from the branch being released.  The
checkout has to hold `main` and its history for this, and a checkout in which git cannot
tell publishes nothing, whatever the version: a development version that reaches TestPyPI
has shown that the final one will be able to ask.
'''
import ast
import pathlib
import subprocess
import sys

from packaging.version import InvalidVersion, Version

ROOT = pathlib.Path(__file__).resolve().parents[2]

#: `main` as a clone of the repository knows it.
MAIN = 'origin/main'


def package_version(root=ROOT):
    ''' `__version__` from `desr/__init__.py`, parsed as `setup.py` parses it. '''
    source = root / 'desr' / '__init__.py'
    for node in ast.parse(source.read_text()).body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if getattr(target, 'id', None) == '__version__':
                    return ast.literal_eval(node.value)
    raise RuntimeError('no __version__ in {}'.format(source))


def release_index(tag, version):
    '''
    `'testpypi'` or `'pypi'` for a tag and the package's version.

    Raises:
        ValueError: If the tag is not `v` followed by exactly the version.
    '''
    if not tag.startswith('v'):
        raise ValueError('the tag {!r} does not start with v'.format(tag))
    try:
        tagged = Version(tag[1:])
    except InvalidVersion:
        raise ValueError('the tag {!r} is not v and a version'.format(tag))
    if tag[1:] != version or tagged != Version(version):
        raise ValueError('the tag {!r} is not the package version {!r}'.format(tag, version))
    return 'testpypi' if tagged.is_prerelease else 'pypi'


def is_on_main(commit='HEAD', main=MAIN, root=ROOT):
    '''
    Whether `main` contains `commit`: the commit is its tip or an ancestor of its tip.

    Raises:
        ValueError: If git cannot tell, as in a checkout without `main`.
    '''
    asked = subprocess.run(
        ['git', '-C', str(root), 'merge-base', '--is-ancestor', commit, main],
        capture_output=True, text=True)
    # 0 and 1 are git's yes and no; anything else is an error, and not an answer.
    if asked.returncode not in (0, 1):
        raise ValueError('git cannot tell whether {} is on main ({}): {}'.format(
            commit, main, asked.stderr.strip()))
    return asked.returncode == 0


if __name__ == '__main__':
    try:
        index = release_index(sys.argv[1], package_version())
        # Asked for every version, though only a final one needs the answer, so that
        # trying a development version also tries the question.
        on_main = is_on_main()
        print('the commit is {} main'.format('on' if on_main else 'not on'), file=sys.stderr)
        if index == 'pypi' and not on_main:
            raise ValueError('the commit is not on main, and a final version is '
                             'published from main')
        print('index={}'.format(index))
    except (IndexError, ValueError) as error:
        sys.exit('not publishing: {}'.format(error))
