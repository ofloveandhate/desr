.. _three-schemes:

The three reduction schemes
=============================

`desr` implements three reductions from Hubert & Labahn :cite:`Hubert2013c`, and
:meth:`~desr.ode_translation.ODETranslator.translate` automatically picks between them.
Each applies to a different shape of system, and
they also disagree about what the reduced system's clock is.  That last point is the one
worth reading carefully, because the same letter can mean two different quantities.

===================== ================ ============================================
Scheme                Hubert & Labahn  Applies when
===================== ================ ============================================
``PARAMETER``         Section 7        every auxiliary is a monomial in the
                                       parameters alone
``DEP_VAR``           Section 6.1      the scaling leaves the independent variable
                                       alone
``GENERAL``           Section 6.2      always
===================== ================ ============================================

:meth:`~desr.ode_translation.ODETranslator.translate` tries them in that order and uses
the first that fits.  :meth:`~desr.ode_translation.ODETranslator.scheme` says which one
that is, without running it.


The parameter scheme
----------------------

The "parameter scheme" is used when every auxiliary is constant,
so every one can be normalised.  The resulting system has fewer
parameters and no auxiliaries at all:

    >>> mm = ODESystem.from_equations(
    ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
    ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
    >>> ODETranslator(mm).scheme()
    ReductionScheme.PARAMETER
    >>> ODETranslator(mm).translate()
    dtau/dtau = 1
    dnu_1/dtau = -kappa_1*nu_1 - kappa_2*nu_1 - nu_1*nu_2 + nu_2
    dnu_2/dtau = kappa_2*nu_1 + nu_1*nu_2 - nu_2
    parameters: kappa_1, kappa_2

Four parameters became two.  The clock is called :math:`\tau` because it is not
:math:`t`:

    >>> reduced = ODETranslator(mm).translate()
    >>> reduced.named_symbols[reduced.independent_variable]
    e_0*k_1*t

Time is now counted in units of :math:`1/(e_0 k_1)`.  Calling that :math:`t` would make
the clock the one symbol in the output whose name lied, so this scheme has always
renamed it.


The dependent-variable scheme
-------------------------------

This scheme applies when the scaling does not move the independent variable — when
:math:`A`'s column for it is zero.  The clock is then invariant exactly as it stands,
so the reduction keeps it rather than coining a symbol for it.  Hubert & Labahn 6.4:

    >>> hl64 = ODESystem.from_equations(['dz_1/dt = z_1*(1+z_1*z_2)',
    ...                                  'dz_2/dt = z_2*(1/t - z_1*z_2)'])
    >>> translator = ODETranslator(hl64)
    >>> translator.scheme()
    ReductionScheme.DEP_VAR
    >>> translator.scaling_matrix[:, hl64.independent_variable_index]
    Matrix([[0]])
    >>> translator.translate()
    dt/dt = 1
    dxi_1/dt = xi_1*(-nu_1 - 1)
    dnu_1/dt = nu_1*(1 + 1/t)

The zero column corresponding to the independent variable is the criterion
for this scheme to apply.
**This reduced system's** :math:`t` **is the original** :math:`t`.  Not a rescaled time
that happens to be spelled the same — the same quantity, whatever else the reduction
normalises:

    >>> translator.substitutions()[hl64.independent_variable]
    t

So a solution of the reduced system is already on the original clock, and a time series
needs no conversion.  That is the thing the dependent-variable scheme is *for*, and it
is easy to miss.


The general scheme
--------------------

Always applicable, and the fallback.  It carries the auxiliaries it does not normalise as variables of their
own — they are the quadratures you integrate afterwards to get back — and keeps the
original system's own independent variable to integrate against.

Hubert & Labahn 6.6 is a general reduction that keeps :math:`t`:

    >>> hl66 = ODESystem.from_equations(
    ...     ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
    ...      'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
    >>> ODETranslator(hl66).scheme()
    ReductionScheme.GENERAL
    >>> ODETranslator(hl66).translate()
    dt/dt = 1
    dxi_1/dt = xi_1*(2*nu_1*nu_2/3 - 1/3)/t
    dnu_1/dt = nu_1*(nu_1*nu_2 - 1)/t
    dnu_2/dt = nu_2*(nu_2 + 1)/t

Note the scheme is ``GENERAL``, not ``DEP_VAR``: the scaling *does* move :math:`t`
here, since :math:`A`'s column for it is :math:`3`, not zero.


The clock, and when it is still ``t``
---------------------------------------

The general scheme runs two further steps by default, and both can be turned off.
Turning both off gives :cite:`Hubert2013c`'s general reduction, except where a column
of the multiplier is :math:`t` itself, which happens when the scaling leaves time alone.
desr takes such a column as the clock under every option.

**Normalising** sets every constant auxiliary to 1, which is the choice of units
described in :ref:`dimensions`.

**Changing the clock** is the other.  Hubert & Labahn's reduced system is written
against the original :math:`t`, which appears in it only as :math:`t\,d/dt`.  When one
of the invariants is :math:`\tau = k t`, with :math:`k` a monomial in the parameters,
that invariant satisfies :math:`t\,d\tau/dt = \tau`, so
:math:`t\,d/dt = \tau\,d/d\tau` and the system can be written against :math:`\tau`
instead.  The reduced system then has one clock, it is dimensionless, and :math:`t`
does not appear.  It is a rescaled time and takes the name a rescaled time gets:

    >>> enzyme = ChemicalReactionNetwork.from_diagram(
    ...     'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
    >>> translator = ODETranslator(enzyme)
    >>> reduced = translator.translate()
    >>> reduced.independent_variable
    tau
    >>> reduced.named_symbols[reduced.independent_variable]
    k_2_3*t

The change does not depend on the normalisation.  With nothing normalised the clock
is the same invariant:

    >>> untouched = translator.translate_general(normalise_parameters=False)
    >>> untouched.independent_variable
    tau
    >>> untouched.named_symbols[untouched.independent_variable]
    k_2_3*t

Declining the step keeps the original clock, with :math:`k_{23} t` beside it as an
invariant of its own, which is Hubert & Labahn's form:

    >>> kept = translator.translate_general(rescale_clock=False)
    >>> kept.independent_variable
    t
    >>> k_2_3, t = sympy.symbols('k_2_3 t')
    >>> k_2_3 * t in kept.named_symbols.values()
    True

The rule is about denotation and not about which scheme ran:

    **The reduced clock is called** :math:`t` **only when it denotes** :math:`t`.

Under the dependent-variable scheme that is always, because the scaling leaves the
clock alone.  Under the general scheme it holds when no invariant is :math:`k t` —
systems like 6.6, whose invariants containing :math:`t` all involve a dependent
variable as well — and for every reduction run with ``rescale_clock=False``.
Under the parameter scheme it never holds.

An invariant such as :math:`k t^2` or :math:`k/t` is not taken as the clock.  It may well be
invariant, but it is not readily interpreted as "time in other units".

So if you are moving numbers between a reduced system and the original, a question to
ask is not which scheme ran but what the clock denotes.
:attr:`~desr.ode_system.ODESystem.named_symbols` answers it for every symbol.

Silviana notes that while implementing between versions 1 and 3 of desr, she spent a TON
of time thinking about these things, and only late in the process was able to
help these steps be clearly delineated in the code.  With this clarity she was able
to provide additional functionality beyond what HL specify, and what was originally
implemented in desr.
