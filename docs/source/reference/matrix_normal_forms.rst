desr.matrix_normal_forms
========================

desr uses the `python-flint <https://flintlib.org/>`_ library to calculate the Hermite normal form of matrices.

matrix_normal_forms should be used for all normal form calculations - other parts of desr should never call the underlying library directly.

This is also where the Smith normal form functions live, which use Hermite normal forms at their core.

.. automodule:: desr.matrix_normal_forms
    :members:
    :undoc-members:
    :show-inheritance:
