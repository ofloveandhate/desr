"""The ``public-names`` directive: a table of ``desr.__all__``.

Each name is listed under the module that defines it, so the link goes to the one place the
object is documented, and the table is read from the package at build time, so it lists
what ``from desr import ...`` offers and nothing else.
"""
import importlib
import inspect

from sphinx.util.docutils import SphinxDirective


def defining_name(obj):
    """The full dotted name of ``obj`` in the module that defines it."""
    if inspect.ismodule(obj):
        return obj.__name__
    return f'{obj.__module__}.{obj.__qualname__}'


class PublicNames(SphinxDirective):
    """``.. public-names:: package`` sets an autosummary of ``package.__all__``."""

    required_arguments = 1

    def run(self):
        package = importlib.import_module(self.arguments[0])
        # The page's automodule makes the package the current module, and autosummary refuses
        # full names under the current module; each entry shows its last part, as imported.
        lines = ['.. currentmodule:: None', '', '.. autosummary::', '   :nosignatures:', '']
        lines += [f'   ~{defining_name(getattr(package, name))}' for name in package.__all__]
        return self.parse_text_to_nodes('\n'.join(lines))


def setup(app):
    app.setup_extension('sphinx.ext.autosummary')
    app.add_directive('public-names', PublicNames)
    return {'parallel_read_safe': True, 'parallel_write_safe': True}
