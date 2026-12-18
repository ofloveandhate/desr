Introduction
============

*desr* is a package used for Differential Equation Symmetry Reduction and is particularly useful for reducing the number of parameters in dynamical systems.


*desr* implements and extends algorithms originally outlined by Evelyne Hubert and George Labahn :cite:`Hubert2013c`.  It further implements reduction on systems with equality constraints and initial conditions.

The preprint :cite:`Tanburn2025` describes an earlier form of this work.  It pre-dates the corrected symbol ordering and the Hermite multiplier normal form that arrived in version 2.0, so the reductions it reports are not the ones this version produces; a revision is in preparation.


The Master's dissertation `Differential Algebra and Applications <http://tanbur.github.io/desr/dissertation/differential_algebra_and_applications.pdf>`_ that inspired this project places the algorithms into the theoretical framework of *differential algebraic geometry*.  The dissertation further shows how to extend them to parameter reduction of arbitrary systems of partial differential equations, though this is not yet implemented in this software.


Installing
----------

From PyPI:

.. code-block:: shell

    pip install desr

The figures also need matplotlib, which desr does not install:

.. code-block:: shell

    pip install matplotlib

From a clone of the repository:

.. code-block:: shell

    pip install .


Running the tests
------------------

The test suite is in ``tests/`` and runs with ``python -m pytest tests/``.  It needs
matplotlib, which desr itself does not.

Doctests are included in most files. To run them, from top level run ``sphinx-build -b doctest docs/source/ build/``, or run the individual submodule of desr as a script, e.g. ``python -m doctest -v module.py``

Building the documentation
---------------------------

- The documentation is hosted online at `readthedocs <https://desr.readthedocs.io>`_.
- `Sphinx <http://www.sphinx-doc.org/en/stable/>`_ - Used to generate the docs.


Contributing
------------

Pull requests and issues on `the GitHub repo <https://github.com/ofloveandhate/desr/>`_ are most certainly welcome.

Authors
-------

- **Richard Tanburn** - *Initial work*
- **Silviana Amethyst** - *Additional implementation, bugfixing, maintenance*

License
-------

This project is licensed under the Apache 2.0 License.

Statement about AI usage
-------------------------

Silviana Amethyst has used AI-assisted programming when making revisions and improvements to this codebase and its documentation.  Commits where AI was used have the AI model listed.  She believes this codebase is significantly better for it -- the litany of TeX parsing bugs alone was worth using it.  Additionally, AI was used for functionality around automatically computed symbol graphs, the switch of the integer linear algebra to FLINT (which earned >100x speedup, and made desr more correct), and tons of bugfixing and subtle issue finding, CI tooling and PyPI releases.  AI assisted in writing the module documentation, and to some extent, in helping improve the examples and prose documentation, again significantly for the better, by making it more accurate and hopefully clear.  The AI found errors more than a decade old...  Of course, us humans, and myself as the current working author of this library, bear responsibility for the correctness and functionality of all of this code and documentation, including that written with the assistance of AI.

Acknowledgments
---------------

- Dr. Heather Harrington and Dr. Emilie Dufresne for their supervision of the dissertation.
- Thomas Close, whose diophantine module earlier versions of desr used for Hermite normal form calculations.
