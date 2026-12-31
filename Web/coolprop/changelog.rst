Changelog for CoolProp
======================

.. Write issue and pull request links with the anonymous form, `#123 <url>`__
   (two trailing underscores).  GitHub issues and pull requests share one number
   space, so a number linked twice with the named form (one underscore) triggers
   a duplicate target name warning in the docs build.

8.2.0
-----

Breaking Changes:

* C++ ``IncompressibleFluid``: ``T_rho`` and ``T_c`` (and so the ``D,P``, ``H,P`` and ``P,S`` inputs) now also need ``IncompressibleFluid::validate()`` on a fluid assembled in C++, as the derivatives and integrals already did in 8.1.0.  Fluids loaded from JSON, including through ``add_fluids_as_JSON``, are unaffected.  ``IncompressibleData`` (new ``ddT2``) and ``IncompressibleFluid`` (new ``data_version``) change their layout, so C++ code that uses them must be rebuilt.  ``add_fluids_as_JSON("INCOMP", ...)`` now rejects a ``saturation_pressure`` fit of a type ``psat()`` cannot evaluate, such as a Chebyshev entry; such a fluid used to load and then fail on every state above ``TminPsat``.
* Results or errors that existing code may depend on change; see Performance and Bug fixes for these and other changes: incompressible ``Cpmass``, enthalpy and entropy (`#3591 <https://github.com/CoolProp/CoolProp/pull/3591>`__); ``-SRK``/``-PengRobinson``/``change_EOS`` saturation, critical and phase results, and a mole fraction other than 1 in any one-component HEOS, ``SRK`` or ``PR`` state, which now raises (`#3635 <https://github.com/CoolProp/CoolProp/pull/3635>`__); two-phase derivatives of tabular mixtures, now refused (`#3634 <https://github.com/CoolProp/CoolProp/pull/3634>`__); Javascript errors, now a plain ``Error`` instead of ``CppException`` (`#3608 <https://github.com/CoolProp/CoolProp/pull/3608>`__).

New features:

* Javascript: ``get_parameter_index`` and ``generate_update_pair``, to reuse one ``AbstractState`` with ``PropsSI``-style keys (`#3606 <https://github.com/CoolProp/CoolProp/pull/3606>`__).
* ``BoundedNewton`` in the C++ solver library (``CoolProp/numerics/Solvers.h``): Newton's method kept inside a sign-change bracket, which bisects whenever a step would leave the bracket or does not shrink fast enough.  Like ``Brent`` it needs opposite signs at the two ends, unless an end is already a root, and raises an error otherwise; it never evaluates the function outside the interval.
* CoolProp for Google Sheets: ``PROPSSI``, ``PROPS1SI`` and ``HAPROPSSI`` as custom functions, from an Apps Script library and a template to copy; see :ref:`GoogleSheets` (`#3616 <https://github.com/CoolProp/CoolProp/pull/3616>`__).
* Javascript: ``AbstractState`` has ``specify_phase`` and ``unspecify_phase`` (`#3632 <https://github.com/CoolProp/CoolProp/pull/3632>`__).
* Mathcad: ``PropsSImulti`` returns derivative outputs such as ``d(Hmass)/d(T)|P`` (`#3638 <https://github.com/CoolProp/CoolProp/issues/3638>`__, `#3639 <https://github.com/CoolProp/CoolProp/pull/3639>`__), and a separate IF97-only add-in for Mathcad Prime is shipped (`#3624 <https://github.com/CoolProp/CoolProp/pull/3624>`__).

Performance:

* PT, HP, PS and PU flashes of PR/SRK mixtures no longer search for critical points on gas states with a liquid root; some cold states now resolve as two-phase, with a lower Gibbs energy (`#3597 <https://github.com/CoolProp/CoolProp/issues/3597>`__).
* **Incompressible fluids are about 3 times faster than in 8.1.0 on the default fits.**  Measured from C++ on ``INCOMP::MEG[0.35]`` with the default Chebyshev fits, a ``T,p`` update with density, heat capacity, enthalpy, entropy, viscosity and conductivity takes 0.61 microseconds in 8.1.0 and 0.19 now, an ``h,p`` flash 1.31 and 0.29, and a ``p,s`` flash 2.14 and 0.61.  The classic polynomial fits (``INCOMP_PREFER_CHEBYSHEV_CALORIC`` false) gain 1.6 times on the full set and 2 times on the flashes.  Where the time went:

  * A state puts its composition into each fit once, when the composition is set, so every later evaluation is a sum over temperature only.
  * For 19 fluids, including ``DowQ``, ``DowJ``, the ``HC`` and ``P*`` series and ``Water`` below 278 K, every update threw and caught an exception in the liquid-phase check below ``TminPsat``; that alone cost about 1.3 microseconds per call, and a single property on ``DowQ`` is now 29 to 41 times faster.
  * The ``h,p``, ``p,s`` and ``D,p`` inversions use Newton's method with the exact derivative inside a bracket (``BoundedNewton``), the same way for both kinds of fit, instead of Brent's method over the whole temperature range (and, for ``D,p`` on the classic fits, ``Polynomial2DFrac::solve_limits``).  The ``h,p`` and ``p,s`` flashes start from a constant-heat-capacity estimate and need about 3.4 iterations at any pressure up to 500 bar.

  The faster evaluation changes the outputs at given ``T,p`` only in the last bits (see Bug fixes for the changes to ``Cpmass``, enthalpy, entropy and reference states): Chebyshev values can differ in the last bit, and on platforms that fuse multiply-adds (aarch64) any fitted value can differ by a few units in the last place.

Bug fixes:

* Javascript: a caught CoolProp error no longer leaks the WebAssembly stack and the C++ exception, which after a few dozen errors made every call fail with "memory access out of bounds"; errors now arrive as an ordinary ``Error`` (`#3608 <https://github.com/CoolProp/CoolProp/pull/3608>`__).
* Superancillaries of all 131 fluids regenerated, accurate to about 1e-14 from the triple point to 0.99 Tc: ``PropyleneGlycol`` saturation pressure and vapor density were too low below about 320 K (`#3599 <https://github.com/CoolProp/CoolProp/issues/3599>`__), and 78 other fluids had saturation pressure off by more than 1e-10 near the triple point.
* Incompressible ``D,P``, ``H,P`` and ``P,S`` inputs (and ``T_c`` in C++) return only a liquid state at the given pressure, above the freezing point and below the boiling point, which are the limits ``checkT`` and ``checkP`` apply.  The first search runs from the freezing point to ``Tmax``; if its result boils, or it finds none, it is repeated up to the boiling point.  Density fits extrapolated below the freezing point turn over, so a valid density used to be reached twice over ``[Tmin, Tmax]`` and the solve failed: over a round trip of every shipped fluid, failures drop from 1114 to 214 of 22099 states on the classic fits and from 1189 to 281 on the Chebyshev fits.  A density reached twice inside the valid range (water near its density maximum) still raises an error rather than returning one of the two temperatures, unless one of them lies exactly at an end of the range, which is then returned; a fit that reaches a value three times can return one of them, as with Brent.  Above the boiling point the fits are extrapolated and enthalpy can fall with temperature again, so a valid liquid state could fail with ``do not bracket the root``: for ``INCOMP::LiqNa`` at 200 bar, every state above about 2080 K failed although the liquid range reaches 2360 K (COO-190).  An enthalpy, entropy or density that belongs to a boiling state at that pressure now raises ``no liquid state at p = ... Pa, where the liquid boils at ... K``.  Other ``H,P`` and ``P,S`` inputs outside the range report ``Inputs in BoundedNewton [...] do not bracket the root`` instead of the same message from ``Brent``; this now includes an enthalpy or entropy that belongs to a temperature between ``Tmin`` and the freezing point, which used to be rejected afterwards with ``below the freezing point``.
* Incompressible ``H,P`` and ``P,S`` inputs taken from a state at exactly ``Tmax`` or the lower end of the range no longer fail with ``do not bracket the root``.  Undoing the reference shift of the enthalpy or entropy rounds, and the rebuilt value could lie one unit in the last place beyond the value at the end of the range; on a fit where entropy is not monotonic the error could instead lead to another temperature with the same entropy.  A temperature whose reported enthalpy or entropy equals the input exactly now counts as the solution.  Of 48 states at ``Tmax`` on 8 fluids, 9 failed before.
* Incompressible fluids that are not valid at 293.15 K (``LBE``, ``LiqNa``, ``NaK``, ``PBB``, ``VMA``, ``IceEA``, ``IceNA``, ``IcePG``, ``ExamplePure``, ``ExampleSolution``) now have their reference state, h = s = 0, at the end of their range nearest to 293.15 K instead of at 293.15 K.  The reference values used to be extrapolated from the fits; with the default Chebyshev fits ``IceNA``'s reference entropy was 2.4e11 J/kg/K, which limited every ``P,S`` input to about 1e-7 K.  Enthalpy and entropy of these fluids change by a constant, and with the default Chebyshev fits ``P,S`` round trips are now exact to about 1e-13 K (COO-203).
* Incompressible ``Cpmass`` (``C``) is now the slope of the enthalpy at constant pressure.  Enthalpy and entropy carry a pressure term from the density fit, so ``C``, which returned the fitted heat capacity ``c``, differed from ``dH/dT`` by an amount proportional to pressure: for ``INCOMP::Water`` at 320 K by 20 J/kg/K (0.5 %) at 100 bar.  The pressure term is now taken from 1 atm, the pressure of the fitted data, instead of from 0 Pa, so ``C`` is ``c - (p - 101325 Pa)*T*d2v/dT2`` with ``v = 1/rho``: unchanged at 1 atm and consistent with ``H`` and ``S`` at any pressure.  The partial derivatives at constant pressure that involve ``H`` or ``S`` (for example ``d(Hmass)/d(T)|P``, ``d(Dmass)/d(Hmass)|P``) use the same slope, and the Prandtl number follows ``C``.  ``Cvmass`` (``O``) is still the fitted ``c``: with a density that depends on temperature only, the model does not define cv.  Enthalpy and entropy change by the pressure term at 1 atm, which is zero at the reference temperature: for the liquids by a few J/kg near room temperature (``INCOMP::Water`` +7 J/kg at 320 K) and up to a few hundred J/kg and a few tenths of J/kg/K at the ends of their range.  For ``INCOMP::Air`` the change is up to 62 kJ/kg (23 kJ/kg at 500 K), and its enthalpy at 1 atm is now monotonic, so ``H,P`` inputs at 1 atm work over its whole range; it remains a 1 atm fit (`#3577 <https://github.com/CoolProp/CoolProp/issues/3577>`__).
* ``set_reference_state`` with a ``REFPROP::`` fluid now raises an error with REFPROP's message when REFPROP rejects the reference state, instead of returning as if it had worked, and applies the state to the named fluid instead of to whichever fluid REFPROP had loaded.  When REFPROP cannot be loaded, the error gives the reason (`#3555 <https://github.com/CoolProp/CoolProp/issues/3555>`__).
* A composition set on a REFPROP predefined mixture (``R410A.MIX``) is kept when REFPROP has to load the mixture again, for example after another fluid was used.  It used to go back to the composition in the file (`#3555 <https://github.com/CoolProp/CoolProp/issues/3555>`__).
* HEOS mixture viscosity and thermal conductivity raise an error naming the component when a pure component, evaluated at the mixture's (T, rho), gives a negative or non-finite value, instead of returning NaN (``PropsSI`` raised with an empty message).  This happens for R32-rich R32/R1234yf liquid such as ``R454B.mix`` (`#3595 <https://github.com/CoolProp/CoolProp/issues/3595>`__).
* Errors instead of garbage or hangs: ``fugacity_coefficient``/``fugacity``/``chemical_potential`` with a component index past the end; VTPR ``set_mole_fractions`` with a wrong-length vector (it kept the rejected vector); phase-envelope refinement and finalization of short envelopes or with a maximum at an end; ``HAPropsSI`` with an entropy below dry air's above the boiling point (it hung); a superancillary whose eigenvalue solve fails.
* BICUBIC/TTSE mixtures: outputs after a two-phase P,S / D,P / D,T / S,T update no longer read outside the phase-envelope arrays; ``first_two_phase_deriv`` and ``first_two_phase_deriv_splined`` are refused (they read the pure-fluid saturation table through the mixture's indices). Both could return a value from unrelated memory.
* HEOS ``-SRK``/``-PengRobinson`` names and ``change_EOS``: saturation is the replacement EOS's own (exact for SRK and PR; it was the original fluid's), and these states cannot build the fluid's shared caloric or melting caches; one-component states refuse mole fractions other than 1.  Pseudo-pure fluids such as ``R410A-SRK`` still use the original ancillaries at Q = 0 and 1.
* ``chemical_potential`` of a pure fluid equals its molar Gibbs energy.  It was off for the fluids whose critical and reducing states differ, among them ``Air`` (about 170 J/mol), ``Methanol``, ``Helium`` and ``R134a``.
* Linux shared library, Java and C# wrappers and tarball need only glibc 2.28; the 8.1.0 files needed 2.43 and did not load on most distributions (`#3611 <https://github.com/CoolProp/CoolProp/issues/3611>`__, `#3615 <https://github.com/CoolProp/CoolProp/pull/3615>`__).
* Saturation states of ``MD3M`` no longer crash on macOS: out-of-bounds access in the superancillary extrema search (`#3598 <https://github.com/CoolProp/CoolProp/pull/3598>`__).
* ``CoolProp::Plot`` (C++ and Python): lines of constant quality of mixtures such as ``R436A`` no longer stop at the cold end with the evaluation budget used up (`#3586 <https://github.com/CoolProp/CoolProp/issues/3586>`__, `#3589 <https://github.com/CoolProp/CoolProp/pull/3589>`__).
* HEOS mixtures: the critical-point search keeps the points it found when a later step fails (``R452C.mix`` raised), so a further point beyond that step is not reported; phase-envelope refinement no longer inserts near-duplicate points (`#3623 <https://github.com/CoolProp/CoolProp/pull/3623>`__).
* Superancillaries added with ``add_fluids_as_JSON`` may have a degree other than 12, which read out of bounds or gave wrong enthalpy, entropy and internal energy; liquid and vapor expansions that do not match are rejected when the caloric curves are built (`#3605 <https://github.com/CoolProp/CoolProp/pull/3605>`__).
* Mathcad: a valid single-output ``PropsSImulti`` call no longer fails after an earlier call with mixed delimiters (`#3637 <https://github.com/CoolProp/CoolProp/pull/3637>`__).

Contributors to this release (everyone with a merged PR since 8.1.0):
`ibell <https://github.com/ibell>`_, `jowr <https://github.com/jowr>`_, `henningjp <https://github.com/henningjp>`_, `lucas-santos-f <https://github.com/lucas-santos-f>`_, `majimtor <https://github.com/majimtor>`_, `jakobreichert <https://github.com/jakobreichert>`_, `gagomat <https://github.com/gagomat>`_, `oleksandrhlushchenko-spec <https://github.com/oleksandrhlushchenko-spec>`_

Issues closed:

* `#178 <https://github.com/CoolProp/CoolProp/issues/178>`__ : Interesting error for critical inputs
* `#1373 <https://github.com/CoolProp/CoolProp/issues/1373>`__ : Calculation of fugacity coefficients for pure substances is partially defect
* `#1851 <https://github.com/CoolProp/CoolProp/issues/1851>`__ : Unable to calculate thermal conductivity for parahydrogen
* `#2656 <https://github.com/CoolProp/CoolProp/issues/2656>`__ : Difference between normal hydrogen and a 75:25 mixture of orthohydrogen and parahydrogen in Refprop and CoolProp
* `#3530 <https://github.com/CoolProp/CoolProp/issues/3530>`__ : [ISSUE] (Docs) Wrapper Documentation Inconsistent with SourceForge Builds
* `#3531 <https://github.com/CoolProp/CoolProp/issues/3531>`__ : [ISSUE] HEOS R454B: H-P flash fails at full-precision inputs but succeeds after rounding
* `#3556 <https://github.com/CoolProp/CoolProp/issues/3556>`__ : preflight.sh silently skips the Catch2 tests with multi-config generators (Visual Studio)
* `#3577 <https://github.com/CoolProp/CoolProp/issues/3577>`__ : Incompressible backend: Cp is not dH/dT at constant p (difference grows with pressure)
* `#3586 <https://github.com/CoolProp/CoolProp/issues/3586>`__ : CoolProp.Plot: lines of constant quality of R436A stop with the evaluation budget used up
* `#3594 <https://github.com/CoolProp/CoolProp/issues/3594>`__ : Google Sheets custom function via WebAssembly in Apps Script: findings, build bugs, and what it needs
* `#3595 <https://github.com/CoolProp/CoolProp/issues/3595>`__ : [ISSUE] Regression in 8.1.0: liquid viscosity of R32/R1234yf mixtures (e.g. R454B) returns NaN / PropsSI raises an empty error
* `#3596 <https://github.com/CoolProp/CoolProp/issues/3596>`__ : [Issue] Dev docs build failing since #3574: sphinxcontrib.mermaid missing from devdocs image
* `#3597 <https://github.com/CoolProp/CoolProp/issues/3597>`__ : [ISSUE] PT flash of cubic mixtures (PR, SRK) up to several hundred times slower in 8.1.0 for gas states with two density roots
* `#3599 <https://github.com/CoolProp/CoolProp/issues/3599>`__ : [ISSUE] PropyleneGlycol superancillary gives wrong saturation pressure and vapor density below ~320 K
* `#3611 <https://github.com/CoolProp/CoolProp/issues/3611>`__ : 8.1.0 Linux shared library requires glibc 2.43 (built on ubuntu-latest = Ubuntu 26.04)
* `#3638 <https://github.com/CoolProp/CoolProp/issues/3638>`__ : Mathcad: PropsSImulti cannot return derivative outputs because the pipe is also a delimiter

Pull requests merged:

* `#3458 <https://github.com/CoolProp/CoolProp/pull/3458>`__ : Changelog: locale-independent number parsing (#3432, #3455)
* `#3567 <https://github.com/CoolProp/CoolProp/pull/3567>`__ : perf(incomp): faster incompressible evaluation and bracketed Newton inversions
* `#3582 <https://github.com/CoolProp/CoolProp/pull/3582>`__ : ci(deps)(deps): Bump actions/setup-java from 6.2.0 to 6.3.0 in the actions group
* `#3583 <https://github.com/CoolProp/CoolProp/pull/3583>`__ : chore: open the 8.2.0dev cycle
* `#3584 <https://github.com/CoolProp/CoolProp/pull/3584>`__ : Octave: RHEL 9 Flatpak docs and simpler ~/.octaverc install (COO-197)
* `#3587 <https://github.com/CoolProp/CoolProp/pull/3587>`__ : ci(deps): Bump @vitest/mocker and vitest in /wrappers/GUI
* `#3589 <https://github.com/CoolProp/CoolProp/pull/3589>`__ : fix(plot): mass-balance check in the quality-line samplers; floor the tracer step (#3586)
* `#3590 <https://github.com/CoolProp/CoolProp/pull/3590>`__ : fix(ci): stop preflight skipping the Catch2 tests with multi-config generators
* `#3591 <https://github.com/CoolProp/CoolProp/pull/3591>`__ : fix(incomp): Cp is the slope of h at constant p; reference state inside the range
* `#3592 <https://github.com/CoolProp/CoolProp/pull/3592>`__ : docs(R): update R wrapper page, fix example NULL output, MSYS2 UCRT64 (COO-166)
* `#3593 <https://github.com/CoolProp/CoolProp/pull/3593>`__ : docs(PHP): rewrite wrapper page for current Ubuntu, PHP 8.5, SWIG 4.4 (COO-167)
* `#3598 <https://github.com/CoolProp/CoolProp/pull/3598>`__ : fix(superancillary): out-of-bounds access when locating extrema
* `#3600 <https://github.com/CoolProp/CoolProp/pull/3600>`__ : fix(cubic): mixture density solve follows its guess instead of searching for critical points (#3597)
* `#3601 <https://github.com/CoolProp/CoolProp/pull/3601>`__ : fix(superanc): regenerate all superancillaries accurate to the triple point; tests that keep it so (#3599)
* `#3602 <https://github.com/CoolProp/CoolProp/pull/3602>`__ : fix(transport): mixture viscosity/conductivity raise instead of returning NaN (#3595)
* `#3603 <https://github.com/CoolProp/CoolProp/pull/3603>`__ : fix(js): build with Emscripten 7 (__EMSCRIPTEN__ guard, missing <iterator>)
* `#3604 <https://github.com/CoolProp/CoolProp/pull/3604>`__ : docs(agent-notes): fitcheb inject now writes canonical JSON; drop the re-serialize step
* `#3605 <https://github.com/CoolProp/CoolProp/pull/3605>`__ : fix(superanc): fail closed on non-degree-12 caloric builds and failed eigen solves (COO-172)
* `#3606 <https://github.com/CoolProp/CoolProp/pull/3606>`__ : feat(js): bind get_parameter_index and generate_update_pair
* `#3608 <https://github.com/CoolProp/CoolProp/pull/3608>`__ : fix(js): restore the wasm stack and free C++ exceptions that escape to JS
* `#3610 <https://github.com/CoolProp/CoolProp/pull/3610>`__ : ci(deps): Bump cookie from 0.18.1 to 0.18.3 in /wrappers/GUI/src-tauri
* `#3615 <https://github.com/CoolProp/CoolProp/pull/3615>`__ : ci: build every released Linux binary in manylinux_2_28 (glibc 2.28 floor)
* `#3616 <https://github.com/CoolProp/CoolProp/pull/3616>`__ : feat(sheets): CoolProp for Google Sheets as an Apps Script library (COO-227)
* `#3617 <https://github.com/CoolProp/CoolProp/pull/3617>`__ : Errors instead of garbage or hangs: fugacity index, VTPR fractions, phase envelope edges, HAPropsSI entropy hang
* `#3619 <https://github.com/CoolProp/CoolProp/pull/3619>`__ : Fix master: keep the #3617 tests inside the ENABLE_CATCH guard
* `#3621 <https://github.com/CoolProp/CoolProp/pull/3621>`__ : preflight: compile Catch2 sources the way non-Catch builds do (catch-guard)
* `#3623 <https://github.com/CoolProp/CoolProp/pull/3623>`__ : fix(mixtures): envelope refinement inserts no near-duplicate points; critical-point tracer keeps what it found (COO-242, COO-156)
* `#3624 <https://github.com/CoolProp/CoolProp/pull/3624>`__ : ci(mathcad): ship a direct IF97-only Mathcad Prime add-in (COO-211)
* `#3625 <https://github.com/CoolProp/CoolProp/pull/3625>`__ : docs(mathcad): Warn users that AS_factory handles are shared (COO-215)
* `#3626 <https://github.com/CoolProp/CoolProp/pull/3626>`__ : docs(develop): Add the Example Backend code and output (COO-169)
* `#3627 <https://github.com/CoolProp/CoolProp/pull/3627>`__ : Add thermo-props.com to "Projects Using CoolProp"
* `#3631 <https://github.com/CoolProp/CoolProp/pull/3631>`__ : Add HP Calculation tools to projects list
* `#3632 <https://github.com/CoolProp/CoolProp/pull/3632>`__ : feat(js): bind AbstractState.specify_phase and unspecify_phase
* `#3633 <https://github.com/CoolProp/CoolProp/pull/3633>`__ : ci(clang-format): Check .cc, .cxx, .hh, and .hxx files too (COO-247)
* `#3634 <https://github.com/CoolProp/CoolProp/pull/3634>`__ : Tabular mixtures: refuse two-phase derivatives; cache envelope indices after two-phase updates (COO-250)
* `#3635 <https://github.com/CoolProp/CoolProp/pull/3635>`__ : Replaced EOS models (-SRK, -PengRobinson, change_EOS): their own saturation, and no shared caches (COO-249)
* `#3636 <https://github.com/CoolProp/CoolProp/pull/3636>`__ : docs(mathcad): Update CustFunc XML function list [ci skip]
* `#3637 <https://github.com/CoolProp/CoolProp/pull/3637>`__ : fix(mathcad): Reset the delimiter type on each FindDelimiter call
* `#3639 <https://github.com/CoolProp/CoolProp/pull/3639>`__ : fix(mathcad): Return derivative outputs from PropsSImulti
* `#3640 <https://github.com/CoolProp/CoolProp/pull/3640>`__ : ci(deps)(deps): Bump pypa/cibuildwheel from 4.3.5 to 4.4.0 in the actions group
* `#3641 <https://github.com/CoolProp/CoolProp/pull/3641>`__ : ci(deps-dev): Bump vite from 8.3.5 to 8.4.4 in /wrappers/GUI
* `#3644 <https://github.com/CoolProp/CoolProp/pull/3644>`__ : ci(deps): Bump probe-image-size from 7.4.0 to 7.5.0 in /wrappers/GUI

8.1.0
-----

Breaking Changes:

* The ``2DPNG_URL`` fluid parameter and fluid-file field were removed; ChemSpider no longer serves those images.  ``get_fluid_param_string(fluid, "2DPNG_URL")`` now raises an error.
* C++ ``IncompressibleFluid``: the derivative and integrals of the polynomial density and heat-capacity fits are now built by ``validate()`` instead of on every call, so a fluid assembled in C++ must call ``IncompressibleFluid::validate()`` before ``drhodTatPx``, ``dhdTatPxdT`` or ``dsdTatPxdT`` (and so enthalpy and entropy) can be evaluated from a polynomial fit, and again after ``setTbase`` before ``dsdTatPxdT``; until then they raise an error.  Fluids loaded from JSON, including through ``add_fluids_as_JSON``, are unaffected.  ``add_fluids_as_JSON("INCOMP", ...)`` now rejects a ``density`` or ``specific_heat`` entry with an unknown ``type`` even when a Chebyshev entry is present, a Chebyshev fit under the classic name next to a separate ``_cheb`` entry, and classic and Chebyshev density fits that disagree on pure vs solution.
* Pure SRK/PR: ``T,P`` at p <= 0, ``Q,T``/``P,Q`` below the cubic superancillary's low-T end (Tr 0.15-0.33, rising with the acentric factor), and ``T,U`` at T* = Tc(1+1/m)^2 now raise instead of returning a wrong root, and molar ``H,T`` (not unique) is refused for pure SRK/PR/VTPR, as mass-based ``H,T`` already was for every backend; ``rhomolar_critical()`` is the EOS's own value, pc/(Z_c R Tc) (`#3441 <https://github.com/CoolProp/CoolProp/issues/3441>`__).
* Viscosity and thermal conductivity now raise an error for two-phase states (0 < Q < 1) in the HEOS, TTSE and BICUBIC backends, for every input pair; HEOS used to return the single-phase correlation evaluated at the bulk density, and the tabular backends a quality-weighted blend. Q = 0 and Q = 1 still give the saturated-phase values; in HEOS, imposing a phase still gives the metastable value. TTSE and BICUBIC (T, rho) and (T, s) inputs inside the dome now also report ``phase()`` as two-phase (`#3446 <https://github.com/CoolProp/CoolProp/issues/3446>`__, `#3447 <https://github.com/CoolProp/CoolProp/pull/3447>`__).
* The Python ``CoolProp.GUI`` package (the old wxPython GUI and a ``PsychScript.py`` chart script) was removed, so ``import CoolProp.GUI`` now fails.  Its GUI module had not imported since 2015; the desktop GUI is the Tauri app in ``wrappers/GUI`` (`#3472 <https://github.com/CoolProp/CoolProp/issues/3472>`__).
* The deprecated ``coolprop()`` and ``coolpropsi()`` functions of the EES wrapper were removed. ``coolprop()`` worked in kPa and kJ and called the CoolProp v4 API, and it asserted the wrong unit system, so a model that satisfied its own error message was computing states a factor of 1000 away. ``coolpropsi()`` had not worked at all for years, because it called the external function with a string variable that was never assigned. An EES model calling ``coolprop()`` has to be changed to ``PropsSI``, with pressures in Pa and energies in J; its results change, because they were wrong before. ``CoolProp.LIB`` and ``COOLPROP_EES.dlf`` have to be installed from the same release: a mismatched pair now reports that rather than computing (`#3382 <https://github.com/CoolProp/CoolProp/pull/3382>`__).
* The ``COOLPROP_DEBIAN_PACKAGE`` CMake variable and the ``wrappers/DEB`` packaging harness were removed.  The harness had not worked since 2014: a ``cmake-format`` pass broke its version parser, so it produced an empty version string, its ``debian/changelog`` was frozen at 5.0-1 while the tree moved to 8.x, and its ``control`` file depended on a package named ``dl`` that does not exist.  It could not build an installable package, no CI job ran it, and CoolProp is in neither the Debian nor the Ubuntu archive.  Note that CMake does not warn about unknown ``-D`` variables, so a build still passing ``-DCOOLPROP_DEBIAN_PACKAGE=ON`` now configures without error and silently produces no shared library; use ``-DCOOLPROP_SHARED_LIBRARY=ON`` instead.  See `#3388 <https://github.com/CoolProp/CoolProp/issues/3388>`__ for what maintaining Linux packages for the main distributions would require (`#3389 <https://github.com/CoolProp/CoolProp/pull/3389>`__).
* **``CoolProp::parameters`` enum renumbered.**  ``iHmolar_formation`` was inserted after ``idipole_moment`` (`#3309 <https://github.com/CoolProp/CoolProp/pull/3309>`__), so every later parameter's integer value changes.  Code that stores, caches or hard-codes the integer value of a parameter key, rather than looking it up by name, must be rebuilt or updated.  SVDSBTL disk caches are rebuilt once on first use.
* **CMake library consumers and packagers:** the minimum supported CMake
  version is now 3.15.  The exported library targets model CoolProp's C++17,
  header, and link requirements, and nested ``add_subdirectory`` /
  ``FetchContent`` builds no longer add CoolProp install rules by default.
  See the detailed CMake behavior changes below.
* The prebuilt Java wrapper is built again, for Windows, Linux and macOS, and its generated classes are in the ``org.coolprop`` package instead of the default package, so Java code that uses them needs ``import org.coolprop.*;``.  A wrapper built from source keeps the default package unless it is configured with ``-DCOOLPROP_SWIG_OPTIONS="-package org.coolprop"`` (`#3245 <https://github.com/CoolProp/CoolProp/pull/3245>`__, `#3267 <https://github.com/CoolProp/CoolProp/pull/3267>`__, `#3319 <https://github.com/CoolProp/CoolProp/pull/3319>`__).
* C++ ``CoolProp::Plot``: the ``points`` of ``PropertyPlot::calc_isolines`` is now the resolution of an adaptive step, not the number of points of a line (a straight line across the whole chart gets about ``points / 2``, bends get more), and a line can be cut where it leaves the plotted region; read ``Isoline::size()``.  A ``PropertyPlot`` can be moved but no longer copied (`#3345 <https://github.com/CoolProp/CoolProp/issues/3345>`__).

Highlights:

* **Transport properties.**  New and replacement reference correlations for viscosity
  and thermal conductivity, most from the Assael, Huber and Perkins series.  They ship
  as fluid-file data in a new expression language (``"type": "expression"``), which
  writes a correlation as formulas with a declared list of ``state_variables`` instead
  of C++ (`#3185 <https://github.com/CoolProp/CoolProp/pull/3185>`__, `#3333 <https://github.com/CoolProp/CoolProp/pull/3333>`__).  Each is checked against the verification values its
  paper publishes, and any discrepancy is recorded in the fluid file.  A replaced model
  stays in the fluid file behind the new one unless noted.  The viscosities are the
  background only, with no critical enhancement.

  * Ammonia: viscosity and conductivity Monogenidou et al. (2018), replacing Fenghour et al. (1995) and Tufeu et al. (1984).
  * Cyclohexane: conductivity Koutian et al. (2017), new.
  * Ethylbenzene: viscosity Meng et al. (2017), replacing an ECS model from an unpublished source, which is removed.
  * Ethylene: viscosity Sotiriadou et al. (2024) and conductivity Assael et al. (2016), both new.
  * Heavy water: viscosity IAPWS R17-20 (Assael et al. 2021), with its critical enhancement, and conductivity IAPWS R18-21 (Huber et al. 2022), replacing the 2007 formulations.  These two are implemented in C++, not as fluid-file data (`#3415 <https://github.com/CoolProp/CoolProp/pull/3415>`__).
  * Krypton: viscosity Polychroniadou et al. (2022), new; an entropy-scaling correlation in the residual entropy and the second virial coefficient.
  * Methane: viscosity Sotiriadou et al. (2025), replacing Quiñones-Cisneros and Deiters (2006).
  * n-Undecane: viscosity and conductivity Assael et al. (2017), new.
  * Nitrogen: viscosity Huber et al. (2024) and conductivity Sotiriadou et al. (2025), replacing Lemmon and Jacobsen (2004).  R14, whose ECS model uses nitrogen as its reference fluid, changes with it.
  * Novec649: viscosity Wen et al. (2017) and conductivity Perkins et al. (2018), new.
  * Propylene: conductivity Assael et al. (2016), replacing the Huber et al. (2003) ECS model.
  * Propylene glycol: viscosity Velliadou et al. (2022), new.
  * R-1233zd(E): conductivity Perkins et al. (2017), new.  Viscosity, which 8.0.0 dropped (`#3330 <https://github.com/CoolProp/CoolProp/issues/3330>`__), is restored with its ``rhosr-CS`` constant refit to the Miyara et al. (2018) liquid data (AAD 2.6%); saturated-liquid values are 29-38% below 7.2.0's, which ran high (`#1826 <https://github.com/CoolProp/CoolProp/issues/1826>`__, `#3335 <https://github.com/CoolProp/CoolProp/pull/3335>`__).
  * R-1234yf and R-1234ze(E): viscosity Huber and Assael (2016), replacing the Purdue ``rhosr-CS`` model; the unpublished 2015 ECS fits are removed.
  * R-161: viscosity and conductivity Tsolakidou et al. (2017), new.
  * R-245fa: viscosity and conductivity Perkins et al. (2016), replacing the Purdue ``rhosr-CS`` viscosity and the Huber et al. (2003) ECS conductivity.
  * R-32: viscosity Velliadou et al. (2022), replacing the Purdue ``rhosr-CS`` model.
  * Tetrahydrofuran: viscosity and conductivity Sotiriadou et al. (2024), new.
  * Xenon: viscosity and conductivity Velliadou et al. (2021), new.

  Four papers print an equation that does not reproduce their own verification table.
  For xenon and ethanol CoolProp follows the published errata; R-161 and krypton have
  none, and the shipped form is the one that reproduces the table.  Viscosity for
  R-134a and ethanol was implemented but is not shipped: R-134a is the ECS reference
  fluid for seven refrigerants, and the ethanol correlation has a pole in reachable
  superheated vapor.  (`#3334 <https://github.com/CoolProp/CoolProp/pull/3334>`__, `#3352 <https://github.com/CoolProp/CoolProp/pull/3352>`__, `#3399 <https://github.com/CoolProp/CoolProp/pull/3399>`__, `#3402 <https://github.com/CoolProp/CoolProp/pull/3402>`__, `#3403 <https://github.com/CoolProp/CoolProp/pull/3403>`__,
  `#3404 <https://github.com/CoolProp/CoolProp/pull/3404>`__, `#3406 <https://github.com/CoolProp/CoolProp/pull/3406>`__, `#3428 <https://github.com/CoolProp/CoolProp/pull/3428>`__)

* **Bollengier liquid-water backend** (``BOLLENGIER::Water``).  Gibbs-explicit
  equation of state of Bollengier, Brown and Shaw, *J. Chem. Phys.* **151**\ :054501
  (2019), covering 240-500 K to 2300 MPa -- including the cold high-pressure
  region where IAPWS-95 refuses below the melting line.  Reproduces the paper's
  own tabulated densities, heat capacities and sound speeds to 5e-6.
  ``PT_INPUTS`` only, liquid only.  A cold high-pressure box
  (p >= 1500 MPa and T <= 255 K), where the published surface is not usable,
  is refused rather than returned.

* **Relocatable CMake package.** See GitHub issue `#2144
  <https://github.com/CoolProp/CoolProp/issues/2144>`_. Static and shared
  CoolProp libraries can now be built and installed in one build. Installation
  exports the config-mode targets ``CoolProp::CoolProp``,
  ``CoolProp::Static``, and ``CoolProp::Shared`` and supports relocation of the
  installed prefix. In a dual build the producer-side
  ``COOLPROP_DEFAULT_LIBRARY`` setting selects the variant exported through
  ``CoolProp::CoolProp``; that choice is baked into the package, while
  consumers can select either explicit variant target.

* Added the :doc:`GERG-2004 and GERG-2008 </coolprop/GERG>` wide-range equations of state for natural gases as two new *strict* backend families (``GERG2004::...``, ``GERG2008::...``).  Strict means the backends admit only the 18 / 21 components each model publishes, carry only that model's own pure-fluid EOS, ideal-gas coefficients, binary reducing parameters and departure functions, use GERG's ``R = 8.314472 J/mol/K`` rather than the CODATA value, and throw rather than answer from a different model — transport properties, superancillaries, and mutable binary interaction parameters are all deliberately unavailable.  Validated against `teqp <https://github.com/usnistgov/teqp>`_ at relative tolerances of 1e-12 on the Helmholtz energies and 1e-10 on pressure, isochoric heat capacity and speed of sound.  See the :doc:`GERG documentation </coolprop/GERG>` for the component tables, the enforced range of validity, the reference-state convention (``h = s = 0`` for the **ideal gas** at 298.15 K / 101325 Pa, which differs from every other CoolProp backend), and the known limitations.  GERG publishes no acentric factor, which CoolProp's VLE and density guess machinery needs; rather than borrow one from a different equation of state, the backends use values **derived** offline from GERG's own equation as :math:`\omega = -1 - \log_{10}(p_{sat}(0.7 T_c)/p_c)` with a converged saturation solve, shipped as a generated table.  Mixture saturation, phase envelopes, VLE flashes and ``DmolarP`` therefore all work.  One limitation deserves calling out here: for **pure** GERG fluids the pressure-plus-caloric input pairs (``HmolarP``, ``PSmolar``, ``PUmolar``) do not work **at all** — through ``PropsSI`` they return ``inf`` plus an error string rather than raising.  That has two separate causes, neither of them the acentric factor: GERG publishes no triple point either, so the flash's temperature bracket falls back to the model's ``Tmin`` instead of the saturation temperature; and the bracket's upper end (1.5x ``Tmax``) is outside the range the backend enforces.  Use ``PT``, ``DmolarT`` or ``DmolarP`` inputs for pure GERG fluids, or ``HEOS`` when you need a caloric input pair.  The published 60-700 K range is applied to every component, so pure helium and hydrogen are supercritical-only and refuse saturation requests; both work normally as mixture components (`#3314 <https://github.com/CoolProp/CoolProp/pull/3314>`__, `#3322 <https://github.com/CoolProp/CoolProp/pull/3322>`__).
* Added wasm32 Python wheels for the Pyodide runtime. These wheels are compatible with Pyodide 0.28.x and later. See the :ref:`Python wrapper docs <python_wasm_demo>` for an example of using these wheels in a browser environment.

New features:

* ``CoolProp::Plot`` computes isolines with the numerics of the CoolPlot package: an adaptive step along the line, a phase-envelope tracer for mixtures instead of a cold flash per point, and isotherms and isobars followed through the two-phase region in vapour quality.  ``Isoline`` reports why a line has gaps (``n_failed``, ``n_outside``, ``reason``), and the new ``CalcSettings`` choose the solver and the spacing of the saturation lines.  Python gets it as ``CoolProp.CoolProp.Plot``, which CoolPlot uses when it is present; ``calc_isolines``, ``isoline_range`` and ``value_at`` release the GIL and hold a lock on the plot.  The type stubs of ``CoolProp.CoolProp`` are now a stub package (``CoolProp/CoolProp/__init__.pyi`` and ``Plot.pyi``), so type checkers find the submodule at ``CoolProp.CoolProp.Plot`` (`#3345 <https://github.com/CoolProp/CoolProp/issues/3345>`__).
* Python: ``AbstractState.update_nogil`` is ``update`` with the GIL released, so that other Python threads run while CoolProp computes.  It is for code that gives each thread its own HEOS, cubic or GERG state; ``update`` itself keeps the GIL, a state must not be used from two threads at once, and it is not safe while another thread changes the configuration or builds the tables of a TTSE or BICUBIC state.
* R-1132a: Akasaka, Low and Lemmon, *Int. J. Thermophys.* **47**:128 (2026) (`#3248 <https://github.com/CoolProp/CoolProp/pull/3248>`__).
* Lead-bismuth eutectic (``INCOMP::LBE``), 400-1100 K (`#3193 <https://github.com/CoolProp/CoolProp/pull/3193>`__).
* ``HFORMATION``: standard ideal-gas enthalpy of formation at 298.15 K, from ATcT for HEOS (`#3309 <https://github.com/CoolProp/CoolProp/pull/3309>`__) and from ``HEATFRMdll`` for REFPROP (`#3349 <https://github.com/CoolProp/CoolProp/pull/3349>`__).
* Incompressible fluids: Chebyshev fits for density and heat capacity, with enthalpy and entropy integrated exactly; ``add_fluids_as_JSON("INCOMP", ...)`` registers fluids at runtime (`#2384 <https://github.com/CoolProp/CoolProp/issues/2384>`__; `#3294 <https://github.com/CoolProp/CoolProp/pull/3294>`__, `#3295 <https://github.com/CoolProp/CoolProp/pull/3295>`__, `#3296 <https://github.com/CoolProp/CoolProp/pull/3296>`__, `#3297 <https://github.com/CoolProp/CoolProp/pull/3297>`__, `#3390 <https://github.com/CoolProp/CoolProp/pull/3390>`__).
* Incompressible fluids: the configuration key ``INCOMP_PREFER_CHEBYSHEV_CALORIC`` (default ``true``) switches density, heat capacity, enthalpy and entropy back to the classic polynomial fits, which are now loaded alongside the Chebyshev fits.  Each ``AbstractState`` keeps the choice it was created with; ``PropsSI`` follows the setting immediately.  The derivative and integrals of the polynomial fits are built once at load time instead of on every call (see Breaking Changes).
* Incompressible fluids: density, heat capacity, viscosity, conductivity, saturation pressure and freezing temperature are evaluated from polynomial and exponential fits without per-call allocation, with identical results.  The ``P,S`` flash on the classic fits now uses a tolerance relative to ``Tmax``, because the absolute tolerance was below what the entropy could resolve and the solver could run out of iterations.  An empty polynomial fit for viscosity, conductivity, saturation pressure or freezing temperature now raises an error instead of returning 0.
* PR/SRK: Péneloux volume translation for mixtures, with a per-component ``c``, and fixes to the pure-fluid paths that ignored ``c`` (`#3353 <https://github.com/CoolProp/CoolProp/pull/3353>`__).
* PR/SRK: ``Tcrit`` and ``pcrit`` can be set per component through ``set_fluid_parameter_double`` (`#3261 <https://github.com/CoolProp/CoolProp/pull/3261>`__).
* Vector ``fugacities()`` and ``chemical_potentials()`` on ``AbstractState``, and all three vector endpoints (with ``fugacity_coefficients()``) in Python and the C API, which also gains a scalar ``AbstractState_get_chemical_potential`` (`#3024 <https://github.com/CoolProp/CoolProp/issues/3024>`__, `#3232 <https://github.com/CoolProp/CoolProp/pull/3232>`__).
* Analytical two-phase derivatives of ``Q`` and ``Qmass`` in ``first_two_phase_deriv`` (`#3260 <https://github.com/CoolProp/CoolProp/issues/3260>`__, `#3263 <https://github.com/CoolProp/CoolProp/pull/3263>`__).
* BICUBIC/TTSE grid size from the factory string, e.g. ``BICUBIC&HEOS?{"grid":{"Nx":40,"Ny":40}}`` (`#3266 <https://github.com/CoolProp/CoolProp/pull/3266>`__).
* ``apply_simple_mixing_rule`` in the ``CoolPropLib.h`` C API (`#3329 <https://github.com/CoolProp/CoolProp/pull/3329>`__).
* EES wrapper for 64-bit EES: ``COOLPROP_EES.dlf64`` and ``CoolProp.LIB64`` for the ``Userlib64`` folder, built, packaged in the Windows installer and released next to the 32-bit pair.  Before, a 64-bit EES configure was refused, so 64-bit EES had no wrapper at all (`#3382 <https://github.com/CoolProp/CoolProp/pull/3382>`__).
* Mathcad wrapper: the low-level ``AbstractState`` API (`#3381 <https://github.com/CoolProp/CoolProp/pull/3381>`__), the ``config_get_*``/``config_set_*`` configuration functions, where the first value set for a key in a session wins (`#3443 <https://github.com/CoolProp/CoolProp/pull/3443>`__), and C++17 fixes (`#3363 <https://github.com/CoolProp/CoolProp/pull/3363>`__).
* Hydrogen mixtures: the Beckmueller et al. (2021) binary models for H2 + CH4, H2 + N2, H2 + CO and H2 + CO2 (*J. Phys. Chem. Ref. Data* **50**:013102), which reproduce the paper's Table S6 test values to about 1-4 ppm and are now the default for these pairs in ``HEOS`` (`#2263 <https://github.com/CoolProp/CoolProp/issues/2263>`__, `#3278 <https://github.com/CoolProp/CoolProp/pull/3278>`__).
* ``C2H6`` alias for ethane (`#3348 <https://github.com/CoolProp/CoolProp/pull/3348>`__).
* Thread safety: all REFPROP access is serialized behind one process-wide lock and each instance reloads its own fluids, so separate instances may be used from separate threads, tabular table builds happen once per dataset under concurrent first use, and configuration and lookup tables initialize under ``call_once`` (`#3422 <https://github.com/CoolProp/CoolProp/pull/3422>`__, `#3423 <https://github.com/CoolProp/CoolProp/pull/3423>`__, `#3424 <https://github.com/CoolProp/CoolProp/pull/3424>`__).

**Behavior changes (potentially breaking):**

* **CMake library and package integration.** See GitHub issue `#2144
  <https://github.com/CoolProp/CoolProp/issues/2144>`_.

  - Library targets now propagate ``cxx_std_17`` to C++ compilation units. A
    downstream target configured for C++11 or C++14 can therefore be promoted
    to C++17; pure-C consumers are unaffected.
  - On Windows, ``CoolProp::Shared`` propagates
    ``COOLPROP_SHARED_LIBRARY_USE``. ``CoolPropLib.h`` consequently declares
    the C API with ``__declspec(dllimport)``, C linkage, and the calling
    convention selected when CoolProp was built. Hand-written declarations
    must use the same convention. Caller-defined ``EXPORT_CODE`` and
    ``CONVENTION`` macros now remain authoritative when ``EXTERNC`` or
    ``__powerpc__`` is defined; Windows ``EXTERNC`` builds also retain their
    symbol-visibility decoration rather than discarding it.
  - Nested ``add_subdirectory`` / ``FetchContent`` builds leave
    ``COOLPROP_INSTALL_CMAKE_PACKAGE`` and
    ``COOLPROP_INSTALL_LEGACY_LAYOUT`` disabled by default and no longer change
    the parent project's install prefix. A parent which intentionally packages
    CoolProp must enable the desired install option explicitly.
  - Build-tree consumers receive the supported ``include/CoolProp`` public
    header tree plus the Eigen and fmt usage requirements, rather than every
    source, development, and third-party include directory used internally by
    CoolProp. Code which included CoolProp's non-public in-tree headers must
    now provide those unsupported include paths itself.
  - The installed package carries the pinned Eigen and fmt headers required by
    CoolProp's public C++ headers under ``include/CoolProp/third_party`` and
    publishes those directories as SYSTEM usage requirements. A downstream
    project which also exposes a different Eigen or fmt revision must avoid
    mixing both revisions in one program. Distribution packagers can instead
    configure with ``-DCOOLPROP_VENDOR_THIRD_PARTY=OFF`` to build against the
    installed ``Eigen3`` (3.4 or newer) and ``fmt`` CMake packages; the
    package then ships neither copy, and consumers must provide both packages.
    Vendored builds fetch the pinned Eigen and fmt sources even with
    ``CPM_USE_LOCAL_PACKAGES=ON``; explicit ``CPM_Eigen_SOURCE`` /
    ``CPM_fmt_SOURCE`` overrides are honored and must point at complete
    source trees, including the upstream license files.
  - ``COOLPROP_EXTERNC_LIBRARY`` now adds ``EXTERNC`` to the library targets'
    public compile definitions, so consumers of those targets compile with it
    too.
  - An explicitly supplied top-level ``CMAKE_INSTALL_PREFIX`` is now honored.
    With no explicit prefix, a top-level CoolProp build keeps the historical
    ``<source>/install_root`` default; when CMake-package installation is
    enabled that tree can additionally contain the conventional ``bin``,
    ``lib``, ``include``, ``lib/cmake/CoolProp``, and ``share/licenses``
    directories, as applicable to the selected library variants.
  - An empty ``COOLPROP_INSTALL_PREFIX``, or an empty explicit top-level
    ``CMAKE_INSTALL_PREFIX``, is now a configure error. Install destinations
    are relative, so either would otherwise install into the filesystem root.
  - MSVC runtime selection is target-local for CoolProp libraries and linked
    in-tree executables. ``COOLPROP_MSVC_STATIC`` and
    ``COOLPROP_MSVC_DYNAMIC`` no longer rewrite the global C and C++ flags of
    unrelated targets in a parent build. Debug configurations always use the
    corresponding debug CRT; the legacy ``COOLPROP_MSVC_DEBUG`` option remains
    accepted but no longer changes that selection.
  - Configuring a CoolProp library requires CMake's ``Threads`` package. The
    installed static target records that link dependency; a shared-only
    installed package does not impose it on consumers.
  - In a dual static/shared producer build, the un-namespaced ``CoolProp``
    build-tree target is an INTERFACE selector and is not itself a build-system
    target. Build the normal ``all`` target or the concrete
    ``CoolProp_static`` / ``CoolProp_shared`` target instead of invoking
    ``cmake --build ... --target CoolProp``.

* **Source builds use ccache automatically.**  Compiles go through ``ccache`` when it is found, with the Makefile and Ninja generators (not Visual Studio or Xcode), unless a ``CMAKE_C_COMPILER_LAUNCHER`` or ``CMAKE_CXX_COMPILER_LAUNCHER`` is already set as a variable or in the environment.  With MSVC, only ``/Z7`` debug information can be cached, not the default ``/Zi``.  Configure with ``-DCOOLPROP_USE_CCACHE=OFF`` to opt out (`#3369 <https://github.com/CoolProp/CoolProp/pull/3369>`__).

* **Compositions with two or more exactly-zero mole fractions no longer return
  NaN for the bulk properties.**  ``GERG2008ReducingFunction::f_Y_ij``
  evaluates :math:`x_i x_j (x_i + x_j) / (\beta^2 x_i + x_j)`, which is
  :math:`0/0` as soon as *two* mole fractions are exactly zero.  Any such
  composition previously produced a NaN reducing temperature and density — and
  therefore NaN for **every** property — **with no error raised anywhere**.
  This affects **all** multi-fluid backends, including the default ``HEOS``,
  and it is exactly the shape a natural-gas analysis arrives in (a full
  component list with most entries zero).  The removable singularity is now
  guarded at the both-zero corner, where its limit is zero.

  Scope, stated precisely.  **Fixed:** the reducing state and everything that
  flows from it — :math:`p`, :math:`\rho`, :math:`\alpha^0`,
  :math:`\alpha^r`, :math:`c_v`, :math:`c_p`, speed of sound, :math:`h`,
  :math:`s`, molar mass.  These now equal, to the last digit, the same
  composition with the zero components trimmed away, where before they were
  NaN.  Also fixed: the **first** composition derivatives, and therefore
  ``fugacity()`` / ``fugacity_coefficient()``, which now match the trimmed
  composition to 1e-12.  Five call sites carried the :math:`0/0` and all five
  are guarded: ``f_Y_ij``, its two first-derivative helper functions
  (``dfYkidxi__constxk`` / ``dfYikdxi__constxk``), and the two expressions
  that the ``XN_DEPENDENT`` branch of ``dYrdxi__constxj`` *inlines* instead of
  calling those helpers.  That last
  one is why a single trailing zero used to be so destructive: the inlined
  loop runs over every component, so ``x[N-1] == 0`` plus one further zero
  anywhere made the whole first derivative NaN.  Results are now invariant
  under component reordering, which they previously were not.

  **Not fixed, and not fixable:** the **second and higher** composition
  derivatives, and therefore phase envelopes, which need
  :math:`\partial \ln \varphi_i / \partial x_j`.  This is a property of the
  function rather than work left undone.  :math:`f_{Y,ij}` is homogeneous of
  degree 2, so its :math:`k`-th composition derivative is homogeneous of
  degree :math:`2 - k`; over non-negative mole fractions the denominator is
  bounded away from zero on the unit directions, giving
  :math:`|\partial^k f(t\mathbf{u})| \le M t^{\,2-k}`.  For :math:`k = 0, 1`
  that vanishes *uniformly in the direction*, so zero is the unique continuous
  extension and guarding is exact.  For :math:`k \ge 2` the degree is zero or
  negative — constant along each ray but different between rays — so no limit
  exists and no substituted value would be correct.  Those derivatives are
  therefore deliberately left as NaN.  If you need a phase envelope, trim the
  zero components out of the composition; the trimmed result is exact.  A
  *single* zero mole fraction was never affected and its infinite-dilution
  behaviour is bit-for-bit unchanged.  Tracked as GitHub
  `#1677 <https://github.com/CoolProp/CoolProp/issues/1677>`__.

* **EES: a failing CoolProp call now stops the EES calculation and shows CoolProp's message.**  EES passes the ``mode`` argument of an external function by reference and reads the call status back from it; the wrapper took it by value and never wrote it, so a failing call returned 0 and the solve carried on with that number.  A model that relied on the silent zero now stops with an error.  The Function Information dialog now shows the example call (`#3382 <https://github.com/CoolProp/CoolProp/pull/3382>`__).

* **Incompressible density and heat capacity come from the new Chebyshev fits, and some values change.**  Where a fluid's Chebyshev entry is an exact conversion of the old polynomial, values are unchanged apart from the rounding below.  For 79 of the 126 fluids shipped in 8.0.0 at least one of the two properties is instead a new fit of the reference data, and its values move.  Of these 155 new fits, half move by less than 2e-4 relative everywhere in the fluid's valid range and 17 move by more than 1% somewhere in it; the largest shifts are about 22% for ``INCOMP::ZM`` heat capacity and 10% for ``INCOMP::LiqNa`` density.  Enthalpy and entropy are integrated from the heat capacity and include pressure terms from the density, so they move with both.  The shipped fluid data is also rounded to 7 significant digits, which moves any fitted property by at most 1.2e-5 relative (`#3296 <https://github.com/CoolProp/CoolProp/pull/3296>`__, `#3297 <https://github.com/CoolProp/CoolProp/pull/3297>`__, `#3390 <https://github.com/CoolProp/CoolProp/pull/3390>`__).

* **``HEOS`` results for H2 + CH4, N2, CO and CO2 mixtures change.**  These pairs now use the Beckmueller et al. (2021) reducing parameters and departure functions.  Before, H2 + CH4 used the GERG-2008 (Kunz and Wagner) departure function and H2 + N2, CO and CO2 had reducing parameters only.  The GERG-2008 records stay in ``mixture_binary_pairs.json`` but cannot be selected; use the ``GERG2008::`` backend for that model (`#3278 <https://github.com/CoolProp/CoolProp/pull/3278>`__).

* **Cubic volume translation is per component.**  On a mixture, ``set_fluid_parameter_double(i, "c", value)`` (also ``"cm"`` and ``"c_m"``) now translates only component ``i``, and the getter reads component ``i``; use the write-only ``"c_all"`` for the previous fluid-wide behavior.  A translation with ``b - c <= 0`` is refused, as is a ``Tcrit``/``pcrit`` change that would produce one (`#3353 <https://github.com/CoolProp/CoolProp/pull/3353>`__).

* **``set_reference_stateS`` now throws on the GERG backends instead of
  silently doing nothing.**  ``set_reference_stateS`` dispatches on the backend
  prefix and had no final ``else``, so an unrecognised prefix returned having
  done nothing at all — not even validating the reference-state string.  The
  GERG backends now raise ``NotImplementedError`` there; every other
  unsupported backend now raises ``ValueError`` (see Bug fixes).

* **Stricter number parsing.**  Hex and out-of-range (``1e400``) numbers are errors in expression formulas, ``HMX.BNC`` text and floating-point ``COOLPROP_*`` settings; a malformed incompressible concentration (``MEG-abc%``, ``MEG-20 %``) raises instead of silently giving 0 or an unscaled value; a floating-point ``COOLPROP_*`` setting with trailing text (``0.25abc``) is rejected (`#3432 <https://github.com/CoolProp/CoolProp/pull/3432>`__, `#3455 <https://github.com/CoolProp/CoolProp/pull/3455>`__).

* **vtable change in an internal header:**
  ``HelmholtzEOSMixtureBackend::set_mixture_parameters()`` is now ``virtual``,
  so the GERG backends can populate the reducing function and excess term from
  their own tables instead of CoolProp's global JSON library.  Adding a virtual
  member function changes the class's vtable layout.  It is **source**
  compatible — no caller needs to change — but **not binary** compatible.
  ``src/Backends/Helmholtz/HelmholtzEOSMixtureBackend.h`` is **not** an
  installed header and ``AbstractState``'s own vtable is unchanged, so
  consumers using the installed public API are unaffected; the recompile
  requirement applies to code built against CoolProp's in-tree ``src/``
  headers.  The new ``backend_families`` / ``backends`` enumerators in
  ``include/CoolProp/DataStructures.h`` are appended at the end of their enums
  and are ABI-safe.

Performance:

* **The mixture PT flash uses the Chebyshev all-roots density solver by default** (``CHEBYSHEV_DENSITY_SOLVER``, now ``true``): 10-25x faster for gas mixtures, built once per component set on first use; densities change only where the previous solvers returned the wrong root (CO2/water gas states); set it to ``false`` for the previous solvers (:ref:`chebyshev-density-solver`).

* **The p,T flash stops recomputing derivatives it already has**, and the
  supercritical-liquid branch, which solved without derivatives at all, now tries a
  derivative method before its bracketed fallback.  ``Householder4`` was doing six
  full derivative evaluations per solve where two suffice.  Compressed water goes
  from 11.96 to 4.97 microseconds, against REFPROP's 4.45
  (`#3360 <https://github.com/CoolProp/CoolProp/pull/3360>`__).

* **Entropy-input density solves invert on a logarithmic density axis.**  ``s ~
  -R*ln(rho)``, so the residual is nearly straight in ``ln(rho)`` where the bracket
  spans 13 to 18 decades of density.  ``SmolarT`` is 2.4x faster at low pressure
  (Water 51.18 to 20.96 microseconds per point) and slower at high pressure (Water
  22.31 to 24.33), the log path running a 1e-12 tolerance rather than 1e-9.  Entropy
  only — ``h`` and ``u`` have no ideal-gas logarithm and stay on the linear axis.
  Together the two changes take a 137-fluid flash-consistency sweep from 3614
  inconsistent points to 2185
  (`#3362 <https://github.com/CoolProp/CoolProp/pull/3362>`__).

* HEOS mixture density solve evaluates only the delta derivatives of alphar it needs, about 3x faster and bit-identical (`#3273 <https://github.com/CoolProp/CoolProp/pull/3273>`__).
* SVDSBTL keeps built surfaces in a bounded process-wide LRU cache, so a repeat backend for the same surface skips the ~80 ms disk load.  The cache is bounded by ``SVDSBTL_SURFACE_CACHE_MAX_ENTRIES`` and ``SVDSBTL_SURFACE_CACHE_MAX_SIZE_MB`` (default 16 surfaces and 512 MB) (`#3244 <https://github.com/CoolProp/CoolProp/pull/3244>`__).
* The mixture p,T flash no longer runs the second-order TPD minimizer on a stability trial that successive substitution has already found stable.  On ``HEOS`` and ``GERG2008`` it is 1.7-2.7x faster for the natural-gas type mixtures benchmarked and 1.1-1.2x faster for humid air (a 10-component natural gas: 9267 to 3902 microseconds on ``HEOS``).  In a 20000-state comparison of those mixtures no phase fraction or failure changed and densities agree to 6e-11 relative.  Most of the near-azeotrope two-phase states this shortcut missed are recovered by the density-branch fix under Bug fixes.  A 7-component natural gas at 211.77 K and 6 MPa, which was returned as single phase, is now two-phase with Q = 0.81 (`#3427 <https://github.com/CoolProp/CoolProp/pull/3427>`__).
* Mixture critical points (``all_critical_points()``, ``T_critical()``) build the L* and M* matrices from whole derivative arrays instead of per-entry nested sums, which removes the O(N^7) cost: a 10-component natural gas goes from 605 s to 10 s on ``HEOS`` and from 137 s to 3.6 s on ``PR`` (`#3560 <https://github.com/CoolProp/CoolProp/issues/3560>`__, `#3563 <https://github.com/CoolProp/CoolProp/pull/3563>`__).
* Python property plots trace isolines instead of flashing every point cold: 255 s to 10 s for the R513A case in discussion #3269 (`#3344 <https://github.com/CoolProp/CoolProp/pull/3344>`__).

Bug fixes:

* ``AbstractState::factory`` refuses empty or >256-component fluid lists and repeated ``::`` prefixes; factory-string options are capped at 64 KiB and tabular/SVDSBTL grid sizes set there at 10\ :sup:`6` points.

* C API: buffer and array lengths are checked before every copy (negative lengths, ``Props1SImulti`` output count, ``get_parameter_information_string`` input), ``Props1``/``Props1SI``/``PropsSI``/``HAPropsSI`` catch exceptions instead of terminating the host, and new ``AbstractState_fluid_names_checkedMemory``/``AbstractState_backend_name_checkedMemory`` take the output-buffer length.

* BICUBIC/TTSE: no out-of-bounds table reads at the grid edges, after a failed update, with ``Ny > Nx``, or before fractions are set; transport-property derivatives are refused.

* ``HEOS::R1233ZD(E)-SRK`` has real temperature and pressure limits; PC-SAFT refuses charged species without water instead of using an unset dielectric constant; a Q=0,S flash on a fluid with no saturated-liquid entropy ancillary (GERG fluids, and HEOS fluids such as Chlorine when superancillaries are off) now raises a clear error instead of starting from uninitialised memory.

* BICUBIC/TTSE mixtures refuse a composition change once their tables are loaded; they kept the first composition's tables and returned its properties (`#3570 <https://github.com/CoolProp/CoolProp/pull/3570>`__).

* HEOS ``DmolarT_INPUTS`` with the phase imposed as two-phase took the density and saturation states from an earlier update, or threw on a fresh state; this also broke the splined two-phase density (``rho_smoothing``) of TTSE and BICUBIC (`#3575 <https://github.com/CoolProp/CoolProp/issues/3575>`__, `#3576 <https://github.com/CoolProp/CoolProp/pull/3576>`__).

* Cubic EOS (SRK/PR): exact Omega constants (`#3515 <https://github.com/CoolProp/CoolProp/pull/3515>`__); P- and T-input flashes, Q,T/P,Q from the superancillary, robust density roots near the critical point and above Tc, T,P phase labels and fresh-state caloric properties (`#3441 <https://github.com/CoolProp/CoolProp/issues/3441>`__).

* Setting ``ALTERNATIVE_REFPROP_PATH``, ``ALTERNATIVE_REFPROP_HMX_BNC_PATH`` or ``ALTERNATIVE_REFPROP_LIBRARY_PATH`` through ``set_config_as_json_string`` to a new value now unloads the loaded REFPROP library, as ``set_config_string`` already did, so the new path takes effect.  Setting one of these keys now also clears a cached failure to load REFPROP, so a corrected path is tried again.  Several REFPROP crashes became errors: with ``REFPROP_USE_GERG`` set, REFPROP is now loaded before the first GERG call instead of after it, so a REFPROP that cannot be loaded raises an error instead of crashing the process, and so does a REFPROP library without ``GERG04dll``; a REFPROP library that opens but whose functions cannot be bound is closed again instead of being reported as loaded on the next attempt; and ``SETPATHdll`` is no longer called when the library in ``COOLPROP_REFPROP_ROOT`` could not be loaded, nor told that the path is longer than it is.  ``set_reference_stateS`` with a ``REFPROP::`` fluid now loads REFPROP from ``COOLPROP_REFPROP_ROOT`` and the ``ALTERNATIVE_REFPROP_*`` settings, like the REFPROP backend, instead of through the system library search path, and raises an error when REFPROP cannot be loaded from there.
* HEOS mixture ``T_critical()``, ``p_critical()`` and ``rhomolar_critical()`` skip unstable critical points instead of throwing when the tracer also found one, e.g. R454B (`#3528 <https://github.com/CoolProp/CoolProp/issues/3528>`__).

* ``set_reference_stateS`` raises ``ValueError`` for backends other than ``HEOS`` and ``REFPROP`` instead of silently doing nothing.

* **Low-density entropy flashes returned wrong densities.**  ``SmolarT`` resolved
  absolute density on a bracket spanning up to 18 decades, so at ``rho = 1e-8``
  mol/m^3 the answer was off by 6.1e-2 relative; it is now 4e-16 to 1e-12 across
  twelve decades, and the ``SmolarT`` panel of the 137-fluid sweep falls from 1446
  inconsistent points to 439
  (`#3362 <https://github.com/CoolProp/CoolProp/pull/3362>`__).

* **The p,T flash did not return the pressure it was given.**  Each density-residual
  evaluation overwrote ``p`` with the equation of state's pressure at the trial
  density, so ``PropsSI("P", "P", p, "T", T, fluid)`` came back 7.4e-10 relative
  away from ``p`` for supercritical nitrogen.  It is now restored exactly, on the
  **pure-fluid** path (`#3360 <https://github.com/CoolProp/CoolProp/pull/3360>`__).
  Properties read after a pure-fluid p,T update are now evaluated at the converged
  density rather than the previous iterate, so bit-exact baselines move in the last
  digits.

* PR/SRK entropy values were too steep in temperature (1.5x to 3x) since 7.2.0; enthalpy and the entropy derivatives were correct (`#3287 <https://github.com/CoolProp/CoolProp/issues/3287>`__, `#3288 <https://github.com/CoolProp/CoolProp/pull/3288>`__).
* Reducing densities of nitrogen, ethylene, orthohydrogen and n-undecane corrected to the published constants, with their superancillaries refit.  Molar saturation densities move by 1e-5 to 3e-5 (nitrogen about 1e-7).  The molar masses of ethylene (28.05376 to 28.05316 g/mol) and orthohydrogen (2.01594 to 2.01588 g/mol) also change to the published values, so for those two the mass densities are essentially unchanged and the per-kg properties move by 2e-5 to 3e-5 (`#3326 <https://github.com/CoolProp/CoolProp/pull/3326>`__, `#3337 <https://github.com/CoolProp/CoolProp/pull/3337>`__).
* ``INCOMP::PCL`` viscosity was 100x too high (`#3384 <https://github.com/CoolProp/CoolProp/issues/3384>`__); ice-slurry conductivity and viscosity data recovered (`#3303 <https://github.com/CoolProp/CoolProp/issues/3303>`__); ``INCOMP::MITSW`` gets a freezing curve from IAPWS-08; incompressible error messages name the fluid and property; the composition limits in the documentation tables were rounded to two decimals, so for MAM2, VCA, VKC and VMG the documented limit was rejected by the backend, and ``ifraction_min`` / ``ifraction_max`` are now documented as the way to read the enforced limits (`#2567 <https://github.com/CoolProp/CoolProp/issues/2567>`__, `#3386 <https://github.com/CoolProp/CoolProp/pull/3386>`__).
* Incompressible ``drhodT`` at ``T == Tbase`` is evaluated exactly instead of interpolated.  With the Chebyshev fits (see Behavior changes) this path is only reached by fluid files without a Chebyshev density, such as fluids registered at runtime, or with ``INCOMP_PREFER_CHEBYSHEV_CALORIC`` set to false.  Unfitted placeholder coefficients are no longer shipped: 16 fluids carried the optimizer's starting guess as if it were a fit, so for example ``INCOMP::LiBr`` returned a viscosity of 1 Pa s and a conductivity of 0 W/m/K.  Those properties now raise an error (`#3294 <https://github.com/CoolProp/CoolProp/pull/3294>`__).
* Mixture PT flash: an imposed phase is honored after ``build_phase_envelope()`` (`#3243 <https://github.com/CoolProp/CoolProp/issues/3243>`__, `#3246 <https://github.com/CoolProp/CoolProp/pull/3246>`__); subcooled liquid no longer returns a spurious middle root (`#3283 <https://github.com/CoolProp/CoolProp/issues/3283>`__, `#3284 <https://github.com/CoolProp/CoolProp/pull/3284>`__); the near-dew two-phase split converges, and the ``XN_INDEPENDENT`` fugacity derivative is corrected (`#3356 <https://github.com/CoolProp/CoolProp/issues/3356>`__, `#3357 <https://github.com/CoolProp/CoolProp/pull/3357>`__).
* Mixture PT flash: a small, nearly pure incipient phase in a wide-boiling mixture, such as water condensing from CO2 just inside its dew point, is found instead of reporting single phase (`#3271 <https://github.com/CoolProp/CoolProp/issues/3271>`__, `#3272 <https://github.com/CoolProp/CoolProp/pull/3272>`__).
* Mixture ``PQ`` and ``QT`` flash at an interior quality satisfy the overall mass balance, which the bubble/dew solver they used met only at Q = 0 and 1; a fallback to it is reported in ``warnstring`` (`#3372 <https://github.com/CoolProp/CoolProp/issues/3372>`__, `#3376 <https://github.com/CoolProp/CoolProp/pull/3376>`__).
* ``fugacity_coefficient`` at ``Q = 0`` or ``Q = 1`` returns the saturated-phase value again instead of throwing, a regression in 8.0.0 (`#3258 <https://github.com/CoolProp/CoolProp/issues/3258>`__, `#3262 <https://github.com/CoolProp/CoolProp/pull/3262>`__).
* Third-order ideal-gas Helmholtz derivatives for mixtures, which tabular mixture table builds need (`#3255 <https://github.com/CoolProp/CoolProp/pull/3255>`__).
* Tabular mixtures: ``update()`` before setting mole fractions raises a clear error instead of crashing (`#3237 <https://github.com/CoolProp/CoolProp/issues/3237>`__, `#3238 <https://github.com/CoolProp/CoolProp/pull/3238>`__).
* REFPROP: ``update_Qmass_pair`` kept stale cached properties (a two-phase viscosity came back as the previous liquid value) (`#3320 <https://github.com/CoolProp/CoolProp/pull/3320>`__); pure fluids with Qmass inputs took the mixture path (`#3336 <https://github.com/CoolProp/CoolProp/pull/3336>`__); a custom ``.FLD`` for a fluid with ``REFPROP_NAME`` ``N/A`` now resolves (`#3241 <https://github.com/CoolProp/CoolProp/issues/3241>`__, `#3242 <https://github.com/CoolProp/CoolProp/pull/3242>`__).
* NaN vapor quality is rejected at ``update()`` on every backend (it could segfault), cubic and PC-SAFT pure fluids check the Qmass range, and IF97 rejects non-finite inputs rather than returning 273.15 K (`#3340 <https://github.com/CoolProp/CoolProp/pull/3340>`__, `#3343 <https://github.com/CoolProp/CoolProp/pull/3343>`__, `#3419 <https://github.com/CoolProp/CoolProp/pull/3419>`__, `#3420 <https://github.com/CoolProp/CoolProp/pull/3420>`__, `#3421 <https://github.com/CoolProp/CoolProp/pull/3421>`__).
* ``HEOS::<fluid>-SRK`` and ``-PengRobinson`` for fluids that exist only in the cubic library (R1233ZD(E), DIETHYLETHER) left the gas constant and molar mass uninitialized, so ``PropsSI("M", ...)`` could return 1.5e-313.  Both are now set, and a Mathias-Copeman alpha is applied when the cubic entry specifies one (`#3343 <https://github.com/CoolProp/CoolProp/pull/3343>`__, `#3416 <https://github.com/CoolProp/CoolProp/pull/3416>`__).
* Cubic ``QT``/``PQ`` inputs with a quality outside [0, 1] returned a density instead of throwing, and a NaN quality on REFPROP returned a plausible state (`#3419 <https://github.com/CoolProp/CoolProp/pull/3419>`__).
* Malformed fluid JSON (mismatched coefficient-vector lengths, an empty viscosity list) raises ``ValueError`` instead of reading or writing out of bounds (`#3408 <https://github.com/CoolProp/CoolProp/pull/3408>`__, `#3413 <https://github.com/CoolProp/CoolProp/pull/3413>`__, `#3414 <https://github.com/CoolProp/CoolProp/pull/3414>`__, `#3416 <https://github.com/CoolProp/CoolProp/pull/3416>`__).
* A fluid that fails to load is no longer listed in ``fluids_list``, and load failures are no longer swallowed (`#3341 <https://github.com/CoolProp/CoolProp/pull/3341>`__).
* Binary interaction parameters supplied with ``set_interaction_parameters``, or from a REFPROP ``HMX.BNC`` file through ``set_departure_functions``, before the first mixture calculation are merged into the built-in library at once.  Before, with ``OVERWRITE_BINARY_INTERACTION`` set, the built-in record for the same pair loaded afterwards and silently replaced the caller's (`#3278 <https://github.com/CoolProp/CoolProp/pull/3278>`__).
* ``rhosr-CS`` viscosity models use the ``x_crossover`` value from the fluid file instead of a hard-coded 2.  All eight shipped ``rhosr-CS`` fluids set it to 2, so no shipped value changes; a fluid added with ``add_fluids_as_JSON`` that sets a different ``x_crossover`` now gets it (`#3339 <https://github.com/CoolProp/CoolProp/pull/3339>`__).
* Two error messages that lost their diagnostic to a ``format()`` argument mismatch (`#3359 <https://github.com/CoolProp/CoolProp/pull/3359>`__).
* Expression transport formulas, ``HMX.BNC`` text for ``set_departure_functions``, incompressible concentrations and ``COOLPROP_*`` settings are read independently of the C locale.  A host that set a decimal-comma ``LC_NUMERIC`` made 10 fluids fail to load, ``HMX.BNC`` files fail to parse, ``INCOMP::MEG-20.5%`` return inf, and a ``COOLPROP_*`` value of ``0.25`` read as 0 (`#3432 <https://github.com/CoolProp/CoolProp/pull/3432>`__, `#3455 <https://github.com/CoolProp/CoolProp/pull/3455>`__).
* PC-SAFT mixtures silently ran with their binary interaction parameters ``kij`` and ``kijT`` read only up to the decimal point (for the shipped values, their integer part, typically 0) when the host set a decimal-comma ``LC_NUMERIC``; they now reach the backend as numbers rather than through text (`#3459 <https://github.com/CoolProp/CoolProp/pull/3459>`__).
* Python plots: saturation lines of pure fluids reach the critical point instead of stopping short with NaN when the last flash fails within 1 K (QT lines) or 100 Pa (PQ lines) of it (`#3409 <https://github.com/CoolProp/CoolProp/pull/3409>`__).
* Python source builds no longer fail after building the same checkout with a different Python version (`#3305 <https://github.com/CoolProp/CoolProp/issues/3305>`__, `#3306 <https://github.com/CoolProp/CoolProp/pull/3306>`__).
* GUI: About-dialog and Sponsor links open the system browser (`#3230 <https://github.com/CoolProp/CoolProp/issues/3230>`__, `#3231 <https://github.com/CoolProp/CoolProp/pull/3231>`__).
* Mixture p,T flash: the stability test trusts its trivial-solution shortcut only for a trial on the feed's density branch, and with ``CHEBYSHEV_DENSITY_SOLVER`` (the default) a trial that ended on the feed's branch is retried on the other branch.  This recovers two-phase states that were reported as single phase, mostly in near-azeotropic blends such as R507A below 235 K, R513A and CO2/ethane (`#3571 <https://github.com/CoolProp/CoolProp/pull/3571>`__).

Packaging and documentation:

* The Python wheel ships ``THIRD_PARTY_NOTICES.md`` with the licenses of everything compiled into it (`#3396 <https://github.com/CoolProp/CoolProp/pull/3396>`__).
* Linux packaging groundwork: an installed ``coolprop.pc`` for pkg-config, a reproducible offline release tarball with vendored dependency sources, ``-DCOOLPROP_REQUIRE_VENDORED_DEPS=ON`` to refuse network fetches at configure time, and OBS recipes in ``dev/packaging`` (`#3388 <https://github.com/CoolProp/CoolProp/issues/3388>`__, `#3393 <https://github.com/CoolProp/CoolProp/pull/3393>`__).
* Nightly builds publish again; the C# builder workflow had been deleted, which broke every nightly deploy after 2026-07-06 (`#3315 <https://github.com/CoolProp/CoolProp/issues/3315>`__, `#3317 <https://github.com/CoolProp/CoolProp/pull/3317>`__); the Java artifact carries the wrapper classes (`#3319 <https://github.com/CoolProp/CoolProp/pull/3319>`__).
* Links to CoolProp's website, documentation and download pages use HTTPS, and dead supporter links are fixed (`#3389 <https://github.com/CoolProp/CoolProp/pull/3389>`__).
* The EES wrapper documentation covers both bitnesses, and ``CoolProp.htm`` lists the property keys in the SI units ``PropsSI`` actually uses, where it had kPa and kJ (`#3382 <https://github.com/CoolProp/CoolProp/pull/3382>`__).
* The incompressible fitting pipeline in ``dev/incompressible_liquids`` needs only numpy and scipy, has a step-by-step README for adding a fluid, and its reference data is audited in ``DATA_AUDIT.md`` (`#3295 <https://github.com/CoolProp/CoolProp/pull/3295>`__).
* The equation-of-state citations for ammonia, helium, n-octane, D4 and dichloroethane point to the published papers instead of placeholders or a thesis.  The coefficients were already the published ones and no value changes, but ``get_BibTeXKey(fluid, "EOS")`` returns the new keys, for example ``Gao-JPCRD-2023`` instead of ``Gao-JPCRD-2020`` (`#3433 <https://github.com/CoolProp/CoolProp/pull/3433>`__, `#3436 <https://github.com/CoolProp/CoolProp/pull/3436>`__).
* The transport-property expression language has its own page, :doc:`/coolprop/TransportExpressions`: the ``TRANSPORT`` slots that accept ``"type": "expression"``, the block keys, the formula syntax, the ``state_variables`` allowlist and load-time checks, and ``CP.Expression`` for compiling and evaluating a block from Python (`#3431 <https://github.com/CoolProp/CoolProp/pull/3431>`__).
* Tabular-backend docs cover mixtures (`#3236 <https://github.com/CoolProp/CoolProp/issues/3236>`__, `#3239 <https://github.com/CoolProp/CoolProp/pull/3239>`__).
* The development docs are rebuilt on every master push again; they had not been rebuilt since 2026-06-26 because the trigger failed silently (`#3439 <https://github.com/CoolProp/CoolProp/issues/3439>`__, `#3442 <https://github.com/CoolProp/CoolProp/pull/3442>`__).

Contributors to this release (everyone with a merged PR since 8.0.0):
`ibell <https://github.com/ibell>`_, `VikramGovindarajan <https://github.com/VikramGovindarajan>`_, `fwitte <https://github.com/fwitte>`_, `jowr <https://github.com/jowr>`_, `pkirkham <https://github.com/pkirkham>`_, `jakobreichert <https://github.com/jakobreichert>`_, `andr1976 <https://github.com/andr1976>`_, `mgreminger <https://github.com/mgreminger>`_, `samuha76 <https://github.com/samuha76>`_, `Tobias-Reiter <https://github.com/Tobias-Reiter>`_, `sebastianlivoni <https://github.com/sebastianlivoni>`_, `henningjp <https://github.com/henningjp>`_, `dusanjaglicic <https://github.com/dusanjaglicic>`_, `lucas-santos-f <https://github.com/lucas-santos-f>`_, `charif-hamza <https://github.com/charif-hamza>`_, `luisbedoia <https://github.com/luisbedoia>`_, `ibarapascal <https://github.com/ibarapascal>`_, `kaern <https://github.com/kaern>`_, `ting2025 <https://github.com/ting2025>`_, `thorade <https://github.com/thorade>`_

Issues closed:

* `#1331 <https://github.com/CoolProp/CoolProp/issues/1331>`__ : Add transport properties for LiBr
* `#2144 <https://github.com/CoolProp/CoolProp/issues/2144>`__ : Provide cmake config files to be used by users via find_package(CoolProp)
* `#2263 <https://github.com/CoolProp/CoolProp/issues/2263>`__ : new departure functions for H2 + (CH4, N2, CO, CO2)
* `#2266 <https://github.com/CoolProp/CoolProp/issues/2266>`__ : Error when evaluating saturated states with tabular interpolation (TTSE and BICUBIC)
* `#2384 <https://github.com/CoolProp/CoolProp/issues/2384>`__ : Adding incompressible fluids during runtime (Python)
* `#2405 <https://github.com/CoolProp/CoolProp/issues/2405>`__ : How is defined reference enthalpy for a new added fluid in `PureFluid.py`?
* `#2567 <https://github.com/CoolProp/CoolProp/issues/2567>`__ : Potentially wrong values for T_freeze of MITSW and LiBr
* `#3024 <https://github.com/CoolProp/CoolProp/issues/3024>`__ : Expose array endpoints for per-component mixture properties (fugacity, fugacity_coefficient, chemical_potential)
* `#3115 <https://github.com/CoolProp/CoolProp/issues/3115>`__ : [SUGGESTION] Cape-Open interface for CoolProp
* `#3230 <https://github.com/CoolProp/CoolProp/issues/3230>`__ : GUI: About-dialog and Sponsor links don't open the browser
* `#3236 <https://github.com/CoolProp/CoolProp/issues/3236>`__ : [ISSUE] The tabular back-end documentation does not mention how to build mixtures
* `#3237 <https://github.com/CoolProp/CoolProp/issues/3237>`__ : [ISSUE] Calling `.update()` on a mixture with tabular back-end without prior `set_mole_fractions` crashes python
* `#3241 <https://github.com/CoolProp/CoolProp/issues/3241>`__ : [ISSUE] REFPROP alias resolution fails if a CoolProp fluid.json is available and within there the refprop name is "N/A"
* `#3243 <https://github.com/CoolProp/CoolProp/issues/3243>`__ : Mixture (HEOS): build_phase_envelope() poisons state cache → specify_phase(iphase_gas)+update(PT_INPUTS) returns liquid root for vapor states
* `#3247 <https://github.com/CoolProp/CoolProp/issues/3247>`__ : [REQUEST] Incorporate new equation of state for HFO‒1132a
* `#3256 <https://github.com/CoolProp/CoolProp/issues/3256>`__ : [ISSUE] REFPROP ".mix" files are not detected when folder is called "MIXTURES"
* `#3258 <https://github.com/CoolProp/CoolProp/issues/3258>`__ : [ISSUE] low level routine that worked in v7 fails in v8
* `#3260 <https://github.com/CoolProp/CoolProp/issues/3260>`__ : [Request] Analytical derivatives of vapor quality Q/Qmass in the two-phase region
* `#3271 <https://github.com/CoolProp/CoolProp/issues/3271>`__ : Mixture PT flash misses near-pure phase split in wide-boiling mixtures (CO2/water) just inside the two-phase boundary
* `#3283 <https://github.com/CoolProp/CoolProp/issues/3283>`__ : HEOS PT flash returns spurious middle-branch root for subcooled-liquid mixture (Methane/Ethane/Propane, knife-edge in T)
* `#3287 <https://github.com/CoolProp/CoolProp/issues/3287>`__ : [ISSUE] Cubic (PR/SRK) backend: entropy **value** is inconsistent with its own analytical `d(S)/d(T)|P` (Smolar/Smass too steep in T)
* `#3302 <https://github.com/CoolProp/CoolProp/issues/3302>`__ : 24 incompressible fluids ship an all-zero composition-conversion fit
* `#3303 <https://github.com/CoolProp/CoolProp/issues/3303>`__ : IceEA/IceNA/IcePG conductivity and viscosity cannot be regenerated — the source CSVs are latin-1 and their loads are commented out
* `#3304 <https://github.com/CoolProp/CoolProp/issues/3304>`__ : dev_checks.yml: most jobs inherit default GITHUB_TOKEN permissions instead of least privilege
* `#3305 <https://github.com/CoolProp/CoolProp/issues/3305>`__ : [ISSUE] Python source build fails with ModuleNotFoundError when the checkout was previously built with a different Python version
* `#3315 <https://github.com/CoolProp/CoolProp/issues/3315>`__ : [ISSUE] Nightly Builds Failing on C# wrapper since July 6, 2026
* `#3330 <https://github.com/CoolProp/CoolProp/issues/3330>`__ : R1233zd(E) lost its viscosity model in v8.0.0 - TRANSPORT block dropped by #2768
* `#3345 <https://github.com/CoolProp/CoolProp/issues/3345>`__ : C++ Plot::Isoline::calc_range has the same cold-flash defect the Python plotting just had (#3344)
* `#3356 <https://github.com/CoolProp/CoolProp/issues/3356>`__ : dln_fugacity_dxj__constT_p_xi applies the XN_DEPENDENT ideal-gas term to the last component under XN_INDEPENDENT
* `#3372 <https://github.com/CoolProp/CoolProp/issues/3372>`__ : [ISSUE] Mixture PQ flash: interior-Q states are solved with a bubble/dew-point solver that has no mass-balance equation
* `#3374 <https://github.com/CoolProp/CoolProp/issues/3374>`__ : [ISSUE]
* `#3384 <https://github.com/CoolProp/CoolProp/issues/3384>`__ : INCOMP::PCL (Paracryol) viscosity is a factor of 100 too high
* `#3439 <https://github.com/CoolProp/CoolProp/issues/3439>`__ : [ISSUE] Dev Docs failing silently and not deploying
* `#3441 <https://github.com/CoolProp/CoolProp/issues/3441>`__ : [ISSUE] Cubic EOS (SRK/PR): P+{H,S,U,D} flashes throw "type not set" — cubic superancillary not wired into pure-fluid phase determination
* `#3446 <https://github.com/CoolProp/CoolProp/issues/3446>`__ : Thermal conductivity failure under the saturation dome
* `#3468 <https://github.com/CoolProp/CoolProp/issues/3468>`__ : DmassQ_INPUTS update leaves a phase imposed: later PT_INPUTS updates on the same AbstractState fail or return wrong states
* `#3472 <https://github.com/CoolProp/CoolProp/issues/3472>`__ : [DOCS] Python wx GUI (CoolProp/GUI) imports Ph and Ts that were removed in 2015
* `#3474 <https://github.com/CoolProp/CoolProp/issues/3474>`__ : [DOCS] Nothing in the docs links to phase_envelope.ipynb.
* `#3479 <https://github.com/CoolProp/CoolProp/issues/3479>`__ : PropertyPlot.calc_isolines(CoolProp.iQ, ...) warns to use calc_sat_range, which it already does
* `#3483 <https://github.com/CoolProp/CoolProp/issues/3483>`__ : PropertyPlot warns "incomplete phase envelope" on every plot, but stays silent when interior quality lines are actually dropped
* `#3488 <https://github.com/CoolProp/CoolProp/issues/3488>`__ : Docs CI replaces conda's NumPy with the newest PyPI NumPy, so SciPy warns on import
* `#3490 <https://github.com/CoolProp/CoolProp/issues/3490>`__ : [ISSUE] IF97 molar H,S inputs overwrite the mass conversion
* `#3497 <https://github.com/CoolProp/CoolProp/issues/3497>`__ : Drop Python versions that are EOL
* `#3528 <https://github.com/CoolProp/CoolProp/issues/3528>`__ : [ISSUE] `p_critical()` fails for R454B.mix: spurious unstable critical point not filtered
* `#3557 <https://github.com/CoolProp/CoolProp/issues/3557>`__ : rhocrit differs by 4.3% between native 'Helium' and 'REFPROP::Helium' backends
* `#3560 <https://github.com/CoolProp/CoolProp/issues/3560>`__ : [ISSUE] "TypicalNaturalGas.mix" Properties
* `#3568 <https://github.com/CoolProp/CoolProp/issues/3568>`__ : Feature: derivatives of transport properties, for dynamic simulations
* `#3575 <https://github.com/CoolProp/CoolProp/issues/3575>`__ : Imposed two-phase DmolarT_INPUTS update reads stale or uninitialized SatL/SatV (breaks first_two_phase_deriv_splined of the tabular backends)

Pull requests merged:

* `#3185 <https://github.com/CoolProp/CoolProp/pull/3185>`__ : feat: runtime expression DSL for transport-property correlations
* `#3193 <https://github.com/CoolProp/CoolProp/pull/3193>`__ : Add lead-bismuth eutectic (LBE) as an incompressible fluid
* `#3229 <https://github.com/CoolProp/CoolProp/pull/3229>`__ : release: open 8.0.1dev development cycle
* `#3231 <https://github.com/CoolProp/CoolProp/pull/3231>`__ : fix(gui): open external links in the system browser via opener plugin
* `#3232 <https://github.com/CoolProp/CoolProp/pull/3232>`__ : feat(mixtures): vector endpoints for per-component fugacity/chemical_potential (#3024)
* `#3235 <https://github.com/CoolProp/CoolProp/pull/3235>`__ : ci(deps)(deps): Bump actions/cache from 5 to 6
* `#3238 <https://github.com/CoolProp/CoolProp/pull/3238>`__ : Guard table loading against set mole fractions
* `#3239 <https://github.com/CoolProp/CoolProp/pull/3239>`__ : Update docs of tabular back-ends for mixture utilization
* `#3242 <https://github.com/CoolProp/CoolProp/pull/3242>`__ : Check both for REFPROPname.empty() or != 'N/A'
* `#3244 <https://github.com/CoolProp/CoolProp/pull/3244>`__ : SVDSBTL: process-wide bounded LRU cache for in-memory surfaces
* `#3245 <https://github.com/CoolProp/CoolProp/pull/3245>`__ : Create java_builder.yml workflow to build JNI Java wrappers
* `#3246 <https://github.com/CoolProp/CoolProp/pull/3246>`__ : fix(flash): honor imposed phase in mixture PT flash after build_phase_envelope (GH #3243)
* `#3248 <https://github.com/CoolProp/CoolProp/pull/3248>`__ : feat(fluids): add R-1132a (Akasaka, Low & Lemmon, IJT 2026)
* `#3249 <https://github.com/CoolProp/CoolProp/pull/3249>`__ : docs(superanc): bump fastchebpure pin to 2026.07.05 (ships R1132a reference)
* `#3250 <https://github.com/CoolProp/CoolProp/pull/3250>`__ : fix(ci): force binary numpy in Linux cibuildwheel test env
* `#3251 <https://github.com/CoolProp/CoolProp/pull/3251>`__ : fix(docs): bump notebook fastchebpure pin; gate secondary pins against drift
* `#3252 <https://github.com/CoolProp/CoolProp/pull/3252>`__ : fix(python): regenerate nanobind stub for vector fugacity endpoints [skip ci]
* `#3254 <https://github.com/CoolProp/CoolProp/pull/3254>`__ : ci(deps)(deps): Bump tauri-apps/tauri-action from 0 to 1
* `#3255 <https://github.com/CoolProp/CoolProp/pull/3255>`__ : fix(mixtures): third-order ideal-gas Helmholtz derivs for mixtures; unbreak docs CI
* `#3257 <https://github.com/CoolProp/CoolProp/pull/3257>`__ : Detect both mixtures or MIXTURES folder analogously to fluids and FLUIDS in REFPROP
* `#3261 <https://github.com/CoolProp/CoolProp/pull/3261>`__ : Add methods for setting Tcrit and pcrit constants in cubic backend.
* `#3262 <https://github.com/CoolProp/CoolProp/pull/3262>`__ : fix(HEOS): fugacity_coefficient at Q=0/Q=1 returns sat-state value (GH #3258)
* `#3263 <https://github.com/CoolProp/CoolProp/pull/3263>`__ : feat(derivs): analytical two-phase derivatives of vapor quality Q/Qmass (#3260)
* `#3264 <https://github.com/CoolProp/CoolProp/pull/3264>`__ : ci(deps): Bump ws from 8.20.0 to 8.21.0 in /wrappers/GUI
* `#3265 <https://github.com/CoolProp/CoolProp/pull/3265>`__ : ci(wheels): drop dead QEMU setup step (Linux builds native on ARM runner)
* `#3266 <https://github.com/CoolProp/CoolProp/pull/3266>`__ : feat(tabular): factory-string grid options for BICUBIC/TTSE (?{"grid":{"Nx":..,"Ny":..}})
* `#3267 <https://github.com/CoolProp/CoolProp/pull/3267>`__ : fix(docs): build Java example with -package org.coolprop; guard empty-package CMake paths (#3245 follow-up)
* `#3268 <https://github.com/CoolProp/CoolProp/pull/3268>`__ : ci(deps)(deps): Bump actions/setup-java from 5.4.0 to 5.5.0 in the actions group
* `#3270 <https://github.com/CoolProp/CoolProp/pull/3270>`__ : ci(deps): Bump serde_with from 3.18.0 to 3.21.0 in /wrappers/GUI/src-tauri
* `#3272 <https://github.com/CoolProp/CoolProp/pull/3272>`__ : fix(flash): recover near-pure phase splits in wide-boiling mixtures (CO2/water)
* `#3273 <https://github.com/CoolProp/CoolProp/pull/3273>`__ : perf(flash): delta-only α^r for the HEOS mixture density solve (~3×)
* `#3274 <https://github.com/CoolProp/CoolProp/pull/3274>`__ : ci(wheels): add build target for Pyodide wasm32 wheels
* `#3278 <https://github.com/CoolProp/CoolProp/pull/3278>`__ : feat(mixtures): add Beckmueller-2021 H2 binary models (H2 + CH4/N2/CO/CO2)
* `#3279 <https://github.com/CoolProp/CoolProp/pull/3279>`__ : ci(deps)(deps): Bump actions/setup-java from 5.5.0 to 5.6.0 in the actions group
* `#3280 <https://github.com/CoolProp/CoolProp/pull/3280>`__ : ci(deps)(deps): Bump actions/setup-node from 6 to 7
* `#3282 <https://github.com/CoolProp/CoolProp/pull/3282>`__ : Add Calcumber link to resources section
* `#3284 <https://github.com/CoolProp/CoolProp/pull/3284>`__ : fix(flash): mixture PT flash returns spurious middle-branch root for subcooled liquid (#3283)
* `#3286 <https://github.com/CoolProp/CoolProp/pull/3286>`__ : Added description to projects using CoolProp
* `#3288 <https://github.com/CoolProp/CoolProp/pull/3288>`__ : fix(cubics): correct PR/SRK entropy value — restore Tc/Tr chain-rule scaling on ideal-gas alpha0 derivatives (#3287)
* `#3289 <https://github.com/CoolProp/CoolProp/pull/3289>`__ : fix(deps): pin brace-expansion 1.x to ^1.1.16 to close ReDoS alert (GHSA-3jxr-9vmj-r5cp)
* `#3291 <https://github.com/CoolProp/CoolProp/pull/3291>`__ : ci(deps)(deps): Bump actions/setup-python from 6 to 7
* `#3294 <https://github.com/CoolProp/CoolProp/pull/3294>`__ : incompressible 1/5: exact T==Tbase derivative, and stop shipping unfitted placeholder coefficients
* `#3295 <https://github.com/CoolProp/CoolProp/pull/3295>`__ : incompressible 2/5: simplify the fitting pipeline and audit the reference data
* `#3296 <https://github.com/CoolProp/CoolProp/pull/3296>`__ : incompressible 3/5: Chebyshev caloric fits — fitter and generated json/ data
* `#3297 <https://github.com/CoolProp/CoolProp/pull/3297>`__ : incompressible 4/5: C++ Chebyshev caloric backend and runtime INCOMP registration (#2384)
* `#3299 <https://github.com/CoolProp/CoolProp/pull/3299>`__ : ci(asan): scope the ASan run to ~[slow], make an overrun a real failure, and fix a fail-open preflight gate
* `#3300 <https://github.com/CoolProp/CoolProp/pull/3300>`__ : ci(deps): Bump postcss from 8.5.15 to 8.5.24 in /wrappers/GUI
* `#3301 <https://github.com/CoolProp/CoolProp/pull/3301>`__ : ci(perf): cache CPM deps across C++ build workflows, add ccache to full-rebuild jobs
* `#3306 <https://github.com/CoolProp/CoolProp/pull/3306>`__ : Apply fix for repeated python builds with different version
* `#3307 <https://github.com/CoolProp/CoolProp/pull/3307>`__ : ci(deps)(deps): Bump the actions group across 1 directory with 2 updates
* `#3309 <https://github.com/CoolProp/CoolProp/pull/3309>`__ : feat: standard enthalpy of formation from ATcT (HFORMATION) — Tier 1 of #1360
* `#3310 <https://github.com/CoolProp/CoolProp/pull/3310>`__ : ci(deps)(deps): Bump pypa/cibuildwheel from 4.1.1 to 4.2.0 in the actions group
* `#3311 <https://github.com/CoolProp/CoolProp/pull/3311>`__ : Add modern CMake package support
* `#3312 <https://github.com/CoolProp/CoolProp/pull/3312>`__ : fix(ci): preflight clang-format and build gates could never fail
* `#3313 <https://github.com/CoolProp/CoolProp/pull/3313>`__ : chore(beads): resync issues.jsonl with bd DB [skip ci]
* `#3314 <https://github.com/CoolProp/CoolProp/pull/3314>`__ : feat(gerg): strict GERG-2004 / GERG-2008 backends
* `#3317 <https://github.com/CoolProp/CoolProp/pull/3317>`__ : ci: restore csharp_builder.yml and guard the release builder list (#3315)
* `#3318 <https://github.com/CoolProp/CoolProp/pull/3318>`__ : docs: require attribution for AI-assisted contributions
* `#3319 <https://github.com/CoolProp/CoolProp/pull/3319>`__ : fix(java): ship wrapper sources in the Java artifact, then release it
* `#3320 <https://github.com/CoolProp/CoolProp/pull/3320>`__ : fix(REFPROP): clear cached state in update_Qmass_pair
* `#3321 <https://github.com/CoolProp/CoolProp/pull/3321>`__ : fix(ci): stop expanding the dispatch input into set_vars' shell
* `#3322 <https://github.com/CoolProp/CoolProp/pull/3322>`__ : fix(gerg): apply the published 60-700 K range verbatim; drop the hs_anchor machinery
* `#3323 <https://github.com/CoolProp/CoolProp/pull/3323>`__ : fix(tests): the two failing tests asserted tolerances nothing guaranteed
* `#3324 <https://github.com/CoolProp/CoolProp/pull/3324>`__ : test: close the fail-opens #3323 left, bound diffx0, and make preflight actually run these tests
* `#3326 <https://github.com/CoolProp/CoolProp/pull/3326>`__ : fix(fluids): reducing densities that disagree with the published value
* `#3327 <https://github.com/CoolProp/CoolProp/pull/3327>`__ : ci(wheels): switch from inline smoke test to smoke_test.py
* `#3328 <https://github.com/CoolProp/CoolProp/pull/3328>`__ : ci(deps)(deps): Bump dawidd6/action-download-artifact from 21 to 24
* `#3329 <https://github.com/CoolProp/CoolProp/pull/3329>`__ : Add apply_simple_mixing_rule to the CoolPropLib C-API
* `#3333 <https://github.com/CoolProp/CoolProp/pull/3333>`__ : Transport expression DSL: per-block state_variables, validated on three 2021-2025 correlations
* `#3334 <https://github.com/CoolProp/CoolProp/pull/3334>`__ : Ship viscosity for ethylene, propylene glycol, THF and krypton as DSL data
* `#3335 <https://github.com/CoolProp/CoolProp/pull/3335>`__ : fix(R1233zd(E)): restore the viscosity model dropped by #2768, and refit its constants
* `#3336 <https://github.com/CoolProp/CoolProp/pull/3336>`__ : fix(REFPROP): Qmass dispatch gate tested a vector that is never size 1
* `#3337 <https://github.com/CoolProp/CoolProp/pull/3337>`__ : feat(fluids): refit superancillaries against the corrected reducing densities
* `#3338 <https://github.com/CoolProp/CoolProp/pull/3338>`__ : docs(plan): audit REFPROP 10.1 transport correlations that supersede CoolProp's
* `#3339 <https://github.com/CoolProp/CoolProp/pull/3339>`__ : fix(transport): rhosr-CS viscosity ignored x_crossover from the fluid file
* `#3340 <https://github.com/CoolProp/CoolProp/pull/3340>`__ : fix(cubics,pcsaft): apply the Qmass [0,1] check on the pure-fluid path
* `#3341 <https://github.com/CoolProp/CoolProp/pull/3341>`__ : fix(fluids): stop leaking orphan names and stop swallowing load failures
* `#3343 <https://github.com/CoolProp/CoolProp/pull/3343>`__ : fix: reject non-finite vapor quality; initialize EquationOfState scalars
* `#3344 <https://github.com/CoolProp/CoolProp/pull/3344>`__ : perf(Plots): trace isolines instead of flashing every point cold (#3269)
* `#3347 <https://github.com/CoolProp/CoolProp/pull/3347>`__ : ci(deps)(deps): Bump actions/setup-java from 5.7.0 to 6.0.0
* `#3348 <https://github.com/CoolProp/CoolProp/pull/3348>`__ : Add 'C2H6' alias for Ethane
* `#3349 <https://github.com/CoolProp/CoolProp/pull/3349>`__ : feat(REFPROP): expose HEATFRMdll through HFORMATION
* `#3352 <https://github.com/CoolProp/CoolProp/pull/3352>`__ : feat(fluids): 11 viscosity correlations as expression data, three following corrected equations
* `#3353 <https://github.com/CoolProp/CoolProp/pull/3353>`__ : feat(cubics): Péneloux volume translation: repair the pure-fluid path, extend it to mixtures
* `#3357 <https://github.com/CoolProp/CoolProp/pull/3357>`__ : fix(flash): converge the near-dew mixture PT two-phase split; fix XN_INDEPENDENT fugacity derivative (#3356)
* `#3359 <https://github.com/CoolProp/CoolProp/pull/3359>`__ : fix(flash): repair two format() calls whose specifiers outnumber their arguments
* `#3360 <https://github.com/CoolProp/CoolProp/pull/3360>`__ : perf(HEOS): stop the p,T flash recomputing derivatives it has, and leave it at the state it solved for
* `#3362 <https://github.com/CoolProp/CoolProp/pull/3362>`__ : perf(HEOS): invert the entropy-input density solve on a logarithmic density axis
* `#3363 <https://github.com/CoolProp/CoolProp/pull/3363>`__ : Mathcad Wrapper C++17 Compliance
* `#3364 <https://github.com/CoolProp/CoolProp/pull/3364>`__ : docs(changelog): record the p,T and entropy-input density solve improvements
* `#3365 <https://github.com/CoolProp/CoolProp/pull/3365>`__ : docs: source-grounded assessment of REFPROP-vs-CoolProp functionality gaps
* `#3368 <https://github.com/CoolProp/CoolProp/pull/3368>`__ : fix(headers): include <cstring> for the memset in CacheArray::clear()
* `#3369 <https://github.com/CoolProp/CoolProp/pull/3369>`__ : build: route compiles through ccache so worktrees stop rebuilding from scratch
* `#3371 <https://github.com/CoolProp/CoolProp/pull/3371>`__ : ci: parallelise the installed-header self-containedness sweep (47.7s -> 11.5s)
* `#3375 <https://github.com/CoolProp/CoolProp/pull/3375>`__ : ci(deps): Bump @vitest/mocker and vitest in /wrappers/GUI
* `#3376 <https://github.com/CoolProp/CoolProp/pull/3376>`__ : fix(flash): reformulate newton_raphson_twophase in lnK and route interior-Q mixture PQ/QT flash there
* `#3377 <https://github.com/CoolProp/CoolProp/pull/3377>`__ : Add FluidProps to projects list
* `#3379 <https://github.com/CoolProp/CoolProp/pull/3379>`__ : ci(deps)(deps): Bump the actions group with 2 updates
* `#3380 <https://github.com/CoolProp/CoolProp/pull/3380>`__ : ci(deps)(deps): Bump signpath/github-action-submit-signing-request from 2 to 3
* `#3381 <https://github.com/CoolProp/CoolProp/pull/3381>`__ : Add Low-Level (AbstractState) API to Mathcad wrapper
* `#3382 <https://github.com/CoolProp/CoolProp/pull/3382>`__ : Ship the EES wrapper for 32-bit and 64-bit EES, retire its deprecated functions, and fix its ABI
* `#3386 <https://github.com/CoolProp/CoolProp/pull/3386>`__ : incompressible: recover ice-slurry transport data, fix PCL viscosity (100x), add MITSW freezing curve, stabilise json output
* `#3387 <https://github.com/CoolProp/CoolProp/pull/3387>`__ : ci(deps): Bump maplibre-gl and plotly.js in /wrappers/GUI
* `#3389 <https://github.com/CoolProp/CoolProp/pull/3389>`__ : Retire dead Debian packaging, HTTPS for CoolProp links, refresh developer and supporter lists
* `#3390 <https://github.com/CoolProp/CoolProp/pull/3390>`__ : Regenerate the incompressible json corpus, and make the rounding contract mechanical
* `#3393 <https://github.com/CoolProp/CoolProp/pull/3393>`__ : build(packaging): FHS install, offline release tarball and OBS recipes (GH #3388 steps 1, 3, 4)
* `#3395 <https://github.com/CoolProp/CoolProp/pull/3395>`__ : Retire Beads; move issue tracking to Linear
* `#3396 <https://github.com/CoolProp/CoolProp/pull/3396>`__ : License compliance: ship THIRD_PARTY_NOTICES.md in the wheel; GUI notices fail closed (COO-31)
* `#3397 <https://github.com/CoolProp/CoolProp/pull/3397>`__ : perf(ci): make preflight 2-3x faster (sharded tests, parallel clang-tidy)
* `#3399 <https://github.com/CoolProp/CoolProp/pull/3399>`__ : feat(fluids): thermal conductivity for 12 fluids (Assael/Huber/Perkins correlations) and nitrogen viscosity
* `#3400 <https://github.com/CoolProp/CoolProp/pull/3400>`__ : feat(spline): tensor-product B-spline evaluator with partials to 2nd order
* `#3401 <https://github.com/CoolProp/CoolProp/pull/3401>`__ : test(expression): drop toolchain-dependent bit-exact CHECKs from golden transport tests
* `#3402 <https://github.com/CoolProp/CoolProp/pull/3402>`__ : feat(fluids): ethylene, propylene and cyclohexane thermal conductivity
* `#3403 <https://github.com/CoolProp/CoolProp/pull/3403>`__ : feat(fluids): R245fa, Novec649, R1233zd(E) thermal conductivity (Perkins et al.)
* `#3404 <https://github.com/CoolProp/CoolProp/pull/3404>`__ : feat(fluids): ammonia, n-undecane and THF thermal conductivity
* `#3405 <https://github.com/CoolProp/CoolProp/pull/3405>`__ : fix(ci): close preflight's fail-open gates and scope lint to changed lines
* `#3406 <https://github.com/CoolProp/CoolProp/pull/3406>`__ : feat(fluids): xenon and nitrogen thermal conductivity, nitrogen viscosity
* `#3408 <https://github.com/CoolProp/CoolProp/pull/3408>`__ : fix(transport): throw on empty TRANSPORT.viscosity list instead of UB
* `#3409 <https://github.com/CoolProp/CoolProp/pull/3409>`__ : Plots: let calc_sat_range's near-critical rescue take effect
* `#3410 <https://github.com/CoolProp/CoolProp/pull/3410>`__ : Bind rhosr-CS vapour coefficients by reference, not by value
* `#3411 <https://github.com/CoolProp/CoolProp/pull/3411>`__ : cmake: make coolprop_hide_json_symbols fail closed, fix its scope bug
* `#3412 <https://github.com/CoolProp/CoolProp/pull/3412>`__ : Make set_reference_stateS refuse unsupported backends instead of no-op
* `#3413 <https://github.com/CoolProp/CoolProp/pull/3413>`__ : fix(alpha0): reject Aly-Lee constant lists that are not length 5 (COO-58)
* `#3414 <https://github.com/CoolProp/CoolProp/pull/3414>`__ : fix(alpha0): check coefficient-vector lengths in ideal-gas terms (COO-60)
* `#3415 <https://github.com/CoolProp/CoolProp/pull/3415>`__ : feat(HeavyWater): IAPWS R17-20 viscosity and R18-21 thermal conductivity
* `#3416 <https://github.com/CoolProp/CoolProp/pull/3416>`__ : fix: residual/departure length checks, reducing-T joins, -SRK MC alpha and R_u, transactional UNIFAC populate (COO-61)
* `#3417 <https://github.com/CoolProp/CoolProp/pull/3417>`__ : test: make [formation] and PC-SAFT binary-pair tests independent of --order rand (COO-62)
* `#3419 <https://github.com/CoolProp/CoolProp/pull/3419>`__ : Validate input vapor quality in one AbstractState helper
* `#3420 <https://github.com/CoolProp/CoolProp/pull/3420>`__ : Reject NaN in quality and composition checks outside update()
* `#3421 <https://github.com/CoolProp/CoolProp/pull/3421>`__ : IF97: reject non-finite inputs at update() entry
* `#3422 <https://github.com/CoolProp/CoolProp/pull/3422>`__ : Initialize Configuration and DataStructures lookup tables under call_once
* `#3423 <https://github.com/CoolProp/CoolProp/pull/3423>`__ : Make TabularDataLibrary and per-dataset table builds thread-safe
* `#3424 <https://github.com/CoolProp/CoolProp/pull/3424>`__ : Serialize all REFPROP access behind one process-wide lock
* `#3426 <https://github.com/CoolProp/CoolProp/pull/3426>`__ : feat(bollengier): Gibbs-explicit liquid-water backend (PT inputs only)
* `#3427 <https://github.com/CoolProp/CoolProp/pull/3427>`__ : perf(flash): skip the TPD Newton minimizer when successive substitution already decided a trial is stable
* `#3428 <https://github.com/CoolProp/CoolProp/pull/3428>`__ : chore(fluids): remove ECS viscosity entries that cannot be independently checked
* `#3430 <https://github.com/CoolProp/CoolProp/pull/3430>`__ : Changelog for 8.1.0; open the 8.1.0dev cycle
* `#3431 <https://github.com/CoolProp/CoolProp/pull/3431>`__ : docs: document the transport-property expression language
* `#3432 <https://github.com/CoolProp/CoolProp/pull/3432>`__ : expression: parse number literals independently of the C locale
* `#3433 <https://github.com/CoolProp/CoolProp/pull/3433>`__ : fix(fluids): cite the published EOS for ammonia, helium, n-octane, D4 and dichloroethane
* `#3434 <https://github.com/CoolProp/CoolProp/pull/3434>`__ : ci: check that the C-ABI headers compile as C99 (COO-106)
* `#3435 <https://github.com/CoolProp/CoolProp/pull/3435>`__ : ci(deps)(deps): Bump dawidd6/action-download-artifact from 24 to 25
* `#3436 <https://github.com/CoolProp/CoolProp/pull/3436>`__ : fix(superanc): restamp source_eos_hash after the citation-only EOS edit in #3433
* `#3437 <https://github.com/CoolProp/CoolProp/pull/3437>`__ : Changelog 8.1.0: add the missing entries and correct the Java entry (into #3430)
* `#3440 <https://github.com/CoolProp/CoolProp/pull/3440>`__ : Fix stale GERG Tmin comments and drop an unused Java 11 CMake flag
* `#3442 <https://github.com/CoolProp/CoolProp/pull/3442>`__ : ci(docs): trigger devdocs with a GitHub App token and fail on HTTP errors
* `#3443 <https://github.com/CoolProp/CoolProp/pull/3443>`__ : Add CoolProp Configuration get/set functions to the Mathcad wrapper
* `#3444 <https://github.com/CoolProp/CoolProp/pull/3444>`__ : fix(ci): make clang-tidy actually check project headers
* `#3447 <https://github.com/CoolProp/CoolProp/pull/3447>`__ : Throw for viscosity/conductivity of two-phase states (#3446)
* `#3450 <https://github.com/CoolProp/CoolProp/pull/3450>`__ : fix(packaging): bump OBS recipes to 8.1.0 to match the opened dev cycle
* `#3451 <https://github.com/CoolProp/CoolProp/pull/3451>`__ : perf(flash): restore mixture PT-flash speed after #3272 — near-pure trials in the stability test, flash-first SS (COO-120)
* `#3452 <https://github.com/CoolProp/CoolProp/pull/3452>`__ : docs(changelog): add the mixture-flash and HAPropsSI PRs that shipped in 8.0.0
* `#3454 <https://github.com/CoolProp/CoolProp/pull/3454>`__ : ci(deps-dev): Bump brace-expansion from 1.1.16 to 1.1.21 in /wrappers/GUI
* `#3455 <https://github.com/CoolProp/CoolProp/pull/3455>`__ : Parse numbers independently of the C locale outside the expression DSL
* `#3457 <https://github.com/CoolProp/CoolProp/pull/3457>`__ : feat(numerics): certified real-root isolation for Chebyshev series via Bernstein subdivision (COO-68)
* `#3459 <https://github.com/CoolProp/CoolProp/pull/3459>`__ : PC-SAFT: read kij/kijT as doubles, not through atof
* `#3460 <https://github.com/CoolProp/CoolProp/pull/3460>`__ : Chebyshev tables of the pressure equation for multi-fluid models (COO-69, stacked on #3457)
* `#3461 <https://github.com/CoolProp/CoolProp/pull/3461>`__ : Non-analytic critical-region terms in the Chebyshev tables (COO-70, stacked on #3460)
* `#3462 <https://github.com/CoolProp/CoolProp/pull/3462>`__ : Chebyshev density solver in the mixture PT flash, behind CHEBYSHEV_DENSITY_SOLVER (COO-71, stacked on #3461)
* `#3463 <https://github.com/CoolProp/CoolProp/pull/3463>`__ : ci(deps)(deps): Bump dawidd6/action-download-artifact from 25 to 27
* `#3465 <https://github.com/CoolProp/CoolProp/pull/3465>`__ : docs: clean up conf.py for linkcheck noise (Part 1)
* `#3466 <https://github.com/CoolProp/CoolProp/pull/3466>`__ : docs: reduce linkcheck false positives and list only broken links (Part 2)
* `#3469 <https://github.com/CoolProp/CoolProp/pull/3469>`__ : ci(deps): Bump source-map-js from 1.2.1 to 1.2.2 in /wrappers/GUI
* `#3470 <https://github.com/CoolProp/CoolProp/pull/3470>`__ : docs: fix dead bibliography links (Part 3)
* `#3471 <https://github.com/CoolProp/CoolProp/pull/3471>`__ : docs: fix unreadable downloads and images in the docs build (Part 4)
* `#3475 <https://github.com/CoolProp/CoolProp/pull/3475>`__ : docs: cache the Incompressibles consistency figure and PDF (Part 5)
* `#3476 <https://github.com/CoolProp/CoolProp/pull/3476>`__ : docs: remove warning noise from the docs build so real issues stand out (Part 6)
* `#3477 <https://github.com/CoolProp/CoolProp/pull/3477>`__ : docs: remove config and tag-file warning noise from the docs build (Part 7)
* `#3480 <https://github.com/CoolProp/CoolProp/pull/3480>`__ : fix(plots): stop calc_isolines from warning about calc_sat_range for iQ lines
* `#3481 <https://github.com/CoolProp/CoolProp/pull/3481>`__ : ci(deps)(deps): Bump pypa/cibuildwheel from 4.2.1 to 4.3.0 in the actions group
* `#3482 <https://github.com/CoolProp/CoolProp/pull/3482>`__ : fix(docs): quiet intentional isoline-sweep warnings in first R290 ph example
* `#3484 <https://github.com/CoolProp/CoolProp/pull/3484>`__ : fix(plots): warn when quality lines are not drawn, not when the envelope is closed
* `#3485 <https://github.com/CoolProp/CoolProp/pull/3485>`__ : fix(plots): drop the "not tested" warning from draw_process and add a test
* `#3487 <https://github.com/CoolProp/CoolProp/pull/3487>`__ : fix(pcsaft): replace fluids in place on OVERWRITE_FLUIDS collisions
* `#3489 <https://github.com/CoolProp/CoolProp/pull/3489>`__ : ci(docs): stop pip from replacing the conda NumPy when installing the wheel
* `#3491 <https://github.com/CoolProp/CoolProp/pull/3491>`__ : fix(IF97) Add HmassSmass switch check for HmolarSmolar input fallthrough
* `#3492 <https://github.com/CoolProp/CoolProp/pull/3492>`__ : Add Thermoprops to projects list
* `#3493 <https://github.com/CoolProp/CoolProp/pull/3493>`__ : fix(flash): DQ/HQ/QS flashes no longer leave the two-phase phase imposed
* `#3494 <https://github.com/CoolProp/CoolProp/pull/3494>`__ : ci(dev_checks): least-privilege GITHUB_TOKEN for every job
* `#3496 <https://github.com/CoolProp/CoolProp/pull/3496>`__ : chore(python): remove the dead wxPython CoolProp.GUI package
* `#3509 <https://github.com/CoolProp/CoolProp/pull/3509>`__ : fix(transport): reject a non-positive rhosr-CS x_crossover
* `#3510 <https://github.com/CoolProp/CoolProp/pull/3510>`__ : Moved phase_envelop notebook out of toctree
* `#3511 <https://github.com/CoolProp/CoolProp/pull/3511>`__ : ci(deps)(deps): Bump the actions group with 2 updates
* `#3512 <https://github.com/CoolProp/CoolProp/pull/3512>`__ : CoolProp::Plot: port CoolPlot's isoline numerics, Python CoolProp.CoolProp.Plot
* `#3513 <https://github.com/CoolProp/CoolProp/pull/3513>`__ : ci(deps-dev): Bump vite from 8.0.16 to 8.3.5 in /wrappers/GUI
* `#3514 <https://github.com/CoolProp/CoolProp/pull/3514>`__ : Add entry for TESPy
* `#3515 <https://github.com/CoolProp/CoolProp/pull/3515>`__ : Cubic: generate the SRK/PR Omega constants from their closed forms
* `#3516 <https://github.com/CoolProp/CoolProp/pull/3516>`__ : docs: add SECURITY.md with a private vulnerability-reporting contact
* `#3518 <https://github.com/CoolProp/CoolProp/pull/3518>`__ : fix(testpypi_delete): tick Warehouse's delete-release acknowledgments
* `#3519 <https://github.com/CoolProp/CoolProp/pull/3519>`__ : Plot: interpolate envelope crossings with a cubic, not linearly
* `#3520 <https://github.com/CoolProp/CoolProp/pull/3520>`__ : fix(IF97): reverse-input phase labels, state reset on throw, HmassSmass in the dome, fast_evaluate edge cases
* `#3521 <https://github.com/CoolProp/CoolProp/pull/3521>`__ : Cubic: pure SRK/PR flashes through the superancillary (P- and T-input, Q,T/P,Q, T,P roots)
* `#3522 <https://github.com/CoolProp/CoolProp/pull/3522>`__ : docs: ignore the last UserWarning in the docs build so real problems stand out (Part 8)
* `#3523 <https://github.com/CoolProp/CoolProp/pull/3523>`__ : Clean up URL redirect messages in Doc Builds output log
* `#3524 <https://github.com/CoolProp/CoolProp/pull/3524>`__ : ci(deps)(deps): Bump pypa/cibuildwheel from 4.3.1 to 4.3.4 in the actions group
* `#3525 <https://github.com/CoolProp/CoolProp/pull/3525>`__ : fix(docs) Add brief Modelica page and ref-link in wrappers table
* `#3526 <https://github.com/CoolProp/CoolProp/pull/3526>`__ : ci(docs): print a link check summary and group output.txt by type
* `#3527 <https://github.com/CoolProp/CoolProp/pull/3527>`__ : fix(docs) Cleanup REFPROP comparison plots for fluid limits and missing models
* `#3529 <https://github.com/CoolProp/CoolProp/pull/3529>`__ : ci(release): keep the linkcheck artifact off SourceForge
* `#3532 <https://github.com/CoolProp/CoolProp/pull/3532>`__ : fix(mixtures): critical-point getters skip unstable points (#3528)
* `#3533 <https://github.com/CoolProp/CoolProp/pull/3533>`__ : (docs) Update Julia wrapper documentation
* `#3534 <https://github.com/CoolProp/CoolProp/pull/3534>`__ : Speed enhancements incompressibles
* `#3536 <https://github.com/CoolProp/CoolProp/pull/3536>`__ : perf(flash): solve warm density roots on the delta-only residual (COO-126)
* `#3537 <https://github.com/CoolProp/CoolProp/pull/3537>`__ : perf(mixtures): compute the reducing-function composition derivatives once per state (COO-124)
* `#3538 <https://github.com/CoolProp/CoolProp/pull/3538>`__ : perf(mixtures): one-pass reducing-function composition derivatives, Hessians included (COO-124)
* `#3540 <https://github.com/CoolProp/CoolProp/pull/3540>`__ : Document the enthalpy/entropy reference state of incompressibles
* `#3541 <https://github.com/CoolProp/CoolProp/pull/3541>`__ : Mark unfitted incompressible composition conversions as not defined
* `#3542 <https://github.com/CoolProp/CoolProp/pull/3542>`__ : Add LiBr viscosity and thermal conductivity
* `#3543 <https://github.com/CoolProp/CoolProp/pull/3543>`__ : Document which inputs work for pseudo-pure fluids in the two-phase region
* `#3544 <https://github.com/CoolProp/CoolProp/pull/3544>`__ : Fix ancillary typos for R1234yf, n-octane and propylene glycol
* `#3545 <https://github.com/CoolProp/CoolProp/pull/3545>`__ : fix(fluids): correct Z-isomer SMILES for R1336mzz and R1234ze
* `#3546 <https://github.com/CoolProp/CoolProp/pull/3546>`__ : fix(fluids): correct InChIKey/InChI errors and fill missing SMILES
* `#3547 <https://github.com/CoolProp/CoolProp/pull/3547>`__ : C API: check buffer and array lengths before every copy
* `#3548 <https://github.com/CoolProp/CoolProp/pull/3548>`__ : Tabular backends: keep table indices inside the grid
* `#3549 <https://github.com/CoolProp/CoolProp/pull/3549>`__ : Factory: bound fluid-string inputs before allocating
* `#3550 <https://github.com/CoolProp/CoolProp/pull/3550>`__ : ci(deps)(deps): Bump the actions group across 1 directory with 2 updates
* `#3552 <https://github.com/CoolProp/CoolProp/pull/3552>`__ : fix(docs) Update SMath Wrapper Docs [ci skip]
* `#3558 <https://github.com/CoolProp/CoolProp/pull/3558>`__ : fix(fluids): correct wrong or missing ChemSpider IDs (COO-171)
* `#3559 <https://github.com/CoolProp/CoolProp/pull/3559>`__ : fix(ci): unbreak Linux CI on ubuntu-26.04 (DeltaOnly bit-exact checks, miniz ftello)
* `#3561 <https://github.com/CoolProp/CoolProp/pull/3561>`__ : ci(deps)(deps): Bump dawidd6/action-download-artifact from 27 to 28
* `#3562 <https://github.com/CoolProp/CoolProp/pull/3562>`__ : Remove the 2DPNG_URL fluid parameter
* `#3563 <https://github.com/CoolProp/CoolProp/pull/3563>`__ : perf(mixtures): build Lstar/Mstar from whole arrays, not O(N^7) scalar chains (#3560)
* `#3564 <https://github.com/CoolProp/CoolProp/pull/3564>`__ : fix(ci): make cppcheck parse CoolProp-Tests.cpp (COO-137)
* `#3565 <https://github.com/CoolProp/CoolProp/pull/3565>`__ : ci: run all PR workflows regardless of base branch
* `#3566 <https://github.com/CoolProp/CoolProp/pull/3566>`__ : ci: publish to (Test)PyPI only from master pushes and v\* tags
* `#3569 <https://github.com/CoolProp/CoolProp/pull/3569>`__ : Fix three reads of uninitialised data that feed property results
* `#3570 <https://github.com/CoolProp/CoolProp/pull/3570>`__ : Tabular mixtures: fix the composition once the tables are loaded
* `#3571 <https://github.com/CoolProp/CoolProp/pull/3571>`__ : fix(flash): stability trials on the feed's density branch miss splits (COO-193, COO-195)
* `#3572 <https://github.com/CoolProp/CoolProp/pull/3572>`__ : Octave wrapper: register with ~/.octaverc on install, and doc refresh (COO-165)
* `#3573 <https://github.com/CoolProp/CoolProp/pull/3573>`__ : Octave install: run ~/.octaverc append in a checked subprocess (COO-196)
* `#3574 <https://github.com/CoolProp/CoolProp/pull/3574>`__ : docs(mixtures): Mermaid flowcharts of the mixture PT flash
* `#3576 <https://github.com/CoolProp/CoolProp/pull/3576>`__ : fix(flash): imposed two-phase DmolarT update uses the saturation states at T (#3575)
* `#3578 <https://github.com/CoolProp/CoolProp/pull/3578>`__ : feat(mixtures): Chebyshev all-roots density solver on by default
* `#3579 <https://github.com/CoolProp/CoolProp/pull/3579>`__ : docs(changelog): 8.1.0 issue/PR lists from the milestone; #3571 entry
* `#3580 <https://github.com/CoolProp/CoolProp/pull/3580>`__ : docs(changelog): 8.1.0 entries for #3570 and #3576


8.0.0
-----

Highlights:

* Added the :doc:`SVDSBTL </coolprop/SVDSBTL>` SVD-compressed tabular lookup backend (factory string ``SVDSBTL&<source>``, where source ∈ {``HEOS``, ``REFPROP``, ``IF97``}).  Combines a region atlas with per-region SVD compression plus a critical-patch fallback to the source backend; produces sub-microsecond per-probe property evaluation in the batched ``fast_evaluate`` path at IAPWS-G13-15 ``T(p, h)`` conformance for water and a single-digit-percent accuracy ceiling for the multi-fluid HEOS-backed presets.  Disk footprint ~7-14 MB per (fluid, input pair, source backend), cached under ``~/.CoolProp/SVDTables/``.  Off by default in ``PropsSI`` — see ``ALLOW_SVDSBTL_IN_PROPSSI``.  See PRs `#2917`, `#2938-#2940`, `#2944-#2957`.
* Added mass-basis vapor quality (``Qmass``) support across HEOS and REFPROP backends, paralleling the existing molar quality (``Q``). Adds a new ``iQmass`` keyed parameter, a ``Qmass()`` accessor on ``AbstractState``, and 8 new ``Qmass``-bearing input pairs (``QmassT_INPUTS``, ``PQmass_INPUTS``, ``QmassSmolar_INPUTS``, ``QmassSmass_INPUTS``, ``HmolarQmass_INPUTS``, ``HmassQmass_INPUTS``, ``DmolarQmass_INPUTS``, ``DmassQmass_INPUTS``). Mixtures supported from day one — REFPROP uses its native ``kq=2`` flag in ``TQFLSHdll``/``PQFLSHdll`` for ``QmassT``/``PQmass``; the other 6 pairs and all HEOS pairs use a TOMS748 root-find on ``Qmolar`` (typically 5–8 iterations).
* Added Chebyshev superancillary functions for the SRK and Peng-Robinson cubic EOS, mirroring the multiparameter-EOS superancillaries from v7 — fast, robust saturation curves for the cubic backends.  The SRK/PR ``Omega`` coefficients are now stored at full precision rather than the historical rounded values.  See PRs `#2744`, `#2745`.
* Large expansion of the fluid and mixture libraries: new / updated pure-fluid EOS for Chlorine (Cl₂), R-1336mzz(Z), R-1130(E), R-1123, R-1224yd(Z), R-1132(E), THF, propylene glycol, vinyl chloride, the R-1233zd(E) international-standard EOS, perfluoro-n-butane / -pentane / -hexane, and 3rd-generation R-1243zf / R-1234yf EOS.  Many new mixture interaction pairs and predefined mixtures, including the Bell-JCED-2025, Bell-IJT-2020 and Bell-JPCRD-2022/2023 models, NIST IR 8570 pairs, JPCRD reference refrigerant mixtures, and the ASHRAE Standard 34 (2026) predefined blends.
* REFPROP backend: saturated-state properties and saturation / two-phase derivatives are now exposed (matching the HEOS surface); imposed-phase ``DmolarSmolar`` and the ``DmassQ`` / ``DmolarQ`` input pairs are wired through the corresponding REFPROP flash routines.  See PRs `#2990`, `#2865`, `#2866`.
* Thread-safety hardening for the native (HEOS / incompressible / HumidAir) code paths: fluid-library static initialization is now race-free, ``HumidAirProp`` uses per-thread Water/Air backends, and shared derivative counters are atomic.  The REFPROP backend remains **not** thread-safe — REFPROP itself is not reentrant, so calls into the ``REFPROP`` backend must still be serialized by the caller.  See PRs `#2800`, `#2831`, `#2855`.
* Tabular backends can now be evaluated directly (cache-bypassing batch ``fast_evaluate``), with new ``TABULAR_NX`` / ``TABULAR_NY`` configuration keys for grid resolution and a fix for a BICUBIC ``PT`` segfault near the saturation curve.  See PRs `#2920`, `#2894`, `#2891`.
* Numerous solver-robustness and graceful-error-handling fixes across the flash and density solvers (illegal quality inputs, zero-/one-length ``PropsSI`` arrays, incompressible molar requests, sub-``TminPsat`` saturation, ancillaries above the reducing temperature, and more).
* **Incompressible backend hardening:** ``(d(rho)/dT)|p`` — and through it every enthalpy/entropy evaluation — now returns the *exact* value at ``T == Tbase`` instead of a tiny linear approximation across the singularity, for the common case where the would-be pole's coefficient is identically zero (the case for every ordinary, non-fractional fit). Added a regression test sweeping every shipped fluid's ``Tbase``, not just a hand-picked few. The :doc:`docs </fluid_properties/Incompressibles>` now explicitly call out that enthalpy/entropy of mixing is not modeled for incompressible solutions. Properties whose fit never actually ran no longer ship the optimizer's placeholder coefficients: querying them — e.g. ``INCOMP::LiBr`` viscosity (was: 1 Pa·s) and conductivity (was: 0 W/m/K), or ``LiBr``/``MITSW`` freezing temperature (was: ~0 K) — now raises a clear "not defined" error instead of returning plausible-looking garbage (issues `#1331`, `#2567`).
* Fast single-phase ``HmolarSmolar`` / ``HmassSmass`` (H,S) flash for fluids that have no superancillary — pseudo-pure fluids (Air, R-404A, R-407C, R-410A, R-507A, SES36) and pure fluids built without one.  These previously fell onto a legacy blind temperature scan (~50 nested entropy solves); they now route the single-phase (h,s)→(T,ρ) solve through the dome-free homotopy legs of the superancillary cascade (supercritical isentrope, ideal-gas departure, and melting-line anchor), which require no saturation curve.  Air H,S inputs drop from ~160 ms to ~40 µs per call (~4000×) with identical results; two-phase or unconverged inputs fall through to the legacy path unchanged.
* Mixture flashes with enthalpy, entropy or internal energy as an input: ``HmolarP``, ``SmolarP``, ``UmolarP``, ``DmolarHmolar``, ``DmolarSmolar`` and ``DmolarUmolar`` (and their mass-basis equivalents) now work for mixtures without a pre-built phase envelope.  They use nested one-dimensional solvers around the Michelsen PT flash, so single- and two-phase states are both handled (`#3148 <https://github.com/CoolProp/CoolProp/pull/3148>`__).
* Mixture PT-flash robustness: the Michelsen phase-split solver converges where it returned grossly unconverged splits (`#3168 <https://github.com/CoolProp/CoolProp/issues/3168>`__, `#3170 <https://github.com/CoolProp/CoolProp/pull/3170>`__); near-dew two-phase states are no longer reported as single-phase liquid (`#3174 <https://github.com/CoolProp/CoolProp/pull/3174>`__); the stable single phase is selected by Gibbs-energy comparison and the envelope-guided two-phase path is fixed (`#3140 <https://github.com/CoolProp/CoolProp/pull/3140>`__); the ``PQ`` / ``QT`` flash with a built phase envelope no longer crashes or fails to converge (`#3192 <https://github.com/CoolProp/CoolProp/issues/3192>`__, `#3196 <https://github.com/CoolProp/CoolProp/pull/3196>`__); and the two-phase density solves are guarded against overflow (`#3187 <https://github.com/CoolProp/CoolProp/pull/3187>`__).
* New native desktop GUI built with Tauri + React (`#2715`), plus a much-expanded Mathcad wrapper and interactive 3D molecule viewers on the fluid documentation pages.
* Build-system modernization: git submodules replaced by CPM.cmake (boost fetched as a trimmed subset from ``CoolProp/boost-headers``), Eigen bumped to 5.0.1, and a broad C++17 cleanup that also cuts compile times.
* Repository-wide code-quality program: enforced ``clang-format`` (pre-commit + CI), diff-only ``clang-tidy``, ``cppcheck``, CodeQL, include-what-you-use, and a single-script ``dev/ci/preflight.sh`` pre-push gate.
* **RapidJSON removed; JSON now on nlohmann/json + Valijson.**  All JSON parsing and JSON-Schema validation were migrated off RapidJSON to `nlohmann/json <https://github.com/nlohmann/json>`_ (with CBOR support) and `Valijson <https://github.com/tristanpenman/valijson>`_, and RapidJSON was deleted from the tree.  Crucially, **no nlohmann/valijson symbols are exported from any shipped binary and no JSON-library type appears in any installed public header**, so the JSON libraries are an internal implementation detail that cannot ODR-clash with a downstream consumer's own copy.  The symbol hiding is enforced at *link* time per shared product (ELF ``--version-script`` / Mach-O ``-unexported_symbols_list``), with CI gates over ``libCoolProp`` and the SWIG wrappers plus an installed-header hygiene check.  See PRs `#3094`, `#3100`, `#3104`, `#3106`, `#3108`, `#3111`, `#3112`, `#3116`, `#3117`.
* **Python wrapper rebuilt on nanobind** — a modern, lower-maintenance binding that ships as a single stable-ABI (``abi3``) wheel per platform on Python ≥ 3.12 (one wheel instead of one per Python version).  The public import tree is preserved, so it is a drop-in for almost all code; the legacy non-SI ``Props`` / ``HAProps`` are removed (use ``PropsSI`` / ``HAPropsSI``).  See the behavior-changes note below.

**Behavior changes (potentially breaking):**

* **WASM / JavaScript wrapper:** composition vectors and phase-envelope
  data now use **native JavaScript arrays** instead of the embind
  ``VectorDouble`` wrapper class. Setters take a JS array directly
  (``AS.set_mole_fractions([0.4, 0.6])``); getters return one
  (``var z = AS.get_mole_fractions(); console.log(z[0]);``);
  ``get_phase_envelope_data()`` returns a plain object whose fields
  (``T``, ``p``, ...) are JS arrays (``data.T[i]``). The
  ``VectorDouble``/``VectorString`` classes have been removed from
  the exposed surface.

* **SWIG-based language wrappers (C#, VB.NET, Java, R, PHP):** the
  generated shared library is now language-prefixed —
  ``CoolPropCsharp`` (C# and VB.NET), ``CoolPropJava``, ``CoolPropR``,
  ``CoolPropPHP`` — instead of ``CoolProp``. This removes the long-
  standing name collision with the conventional CoolProp shared
  library. The CoolProp API (classes, namespaces, functions) is
  unchanged; only the binary filename and the loader reference change.
  Update your ``DllImport`` (C#/VB.NET), ``System.loadLibrary`` (Java),
  or ``dyn.load`` (R) calls to the new name. See GitHub
  `#1674 <https://github.com/CoolProp/CoolProp/issues/1674>`__.

* **Python wrapper: the interface is now built on nanobind.** The hand-written
  Cython ``AbstractState`` interface has been replaced by a `nanobind
  <https://github.com/wjakob/nanobind>`_ core, and the parallel (and
  incomplete) pybind11 interface has been removed. The **public import tree is
  preserved** — ``CoolProp.CoolProp`` (now the nanobind core),
  ``CoolProp.AbstractState``, ``CoolProp.HumidAirProp``, ``CoolProp.State``,
  ``CoolProp.Plots``, ``CoolProp.BibtexParser`` and the rest resolve at exactly
  the same paths — so the large majority of user code needs no change.
  Downstream Cython that ``cimport``\ s CoolProp's ``State`` /
  ``AbstractState`` / ``constants_header`` surface (e.g. PDSim) also keeps
  working: a link-free, capsule-forwarding ``State`` shim preserves the
  cimportable contract. On Python ≥ 3.12 the wrapper ships as a single
  stable-ABI (``abi3``) wheel per platform instead of one wheel per Python
  version (Python 3.9–3.11 get per-version wheels, below nanobind's
  stable-ABI floor).

  ``AbstractState`` is now a genuine Python *type*: ``AbstractState("HEOS",
  "Water")`` still constructs a state, but ``isinstance(x, AbstractState)``
  now works too (previously the factory was a function and the check raised).

  The following **removals are breaking** (all long-deprecated or never part of
  the intended API):

  - the non-SI free function ``Props`` (deprecated behind a warning for years) —
    use ``PropsSI`` (SI units). The ``State`` class keeps its ``Props(key)``
    *method* (a keyed-output accessor); only the free function is gone.
  - the non-SI humid-air function ``HAProps`` — use ``HAPropsSI`` (SI units).
    ``CoolProp.HumidAirProp.HAProps`` now raises with a message pointing at
    ``HAPropsSI``; ``HAPropsSI``, ``HAProps_Aux`` and ``cair_sat`` are unchanged.
  - ``re_split`` (an accidental re-export of Python's ``re.split``) and
    ``rebuildState`` (an internal ``State``-unpickling helper) are no longer
    exported from ``CoolProp.CoolProp``.

* Default ``update`` for ``HmolarQ_INPUTS``, ``QSmolar_INPUTS``,
  ``DmolarQ_INPUTS`` (and their mass-input equivalents) on pure fluids
  now raises :cpapi:`CoolProp::MultipleSolutionsError` when the input
  value admits more than one temperature on the saturation curve. This
  affects water saturated-vapor enthalpy near the 540 K peak, water /
  D2O saturated-liquid density near the 4 °C / 11 °C maximum, and any
  similar non-monotonic input. Single-root inputs continue to work as
  before. To select a branch, use ``update_with_guesses`` with a
  ``guess.T`` set to the target temperature region. See GitHub
  `#2773 <https://github.com/CoolProp/CoolProp/issues/2773>`__.

* New input-pair dispatches in ``update_with_guesses``:
  ``HmolarQ_INPUTS``, ``HmassQ_INPUTS``, ``QSmolar_INPUTS``,
  ``QSmass_INPUTS``, ``DmolarQ_INPUTS``, ``DmassQ_INPUTS`` —
  use ``GuessesStructure.T`` to pick a branch. See
  ``LowLevelAPI.rst`` § *Disambiguating Multiple Saturation Roots*.

* New exception type :cpapi:`CoolProp::MultipleSolutionsError`
  (subclass of :cpapi:`CoolProp::ValueError`).

* **Multicomponent PT-flash results and** ``phase()`` **output change for
  mixtures (#3026).** The blind PT flash for mixtures (Cubic and HEOS
  backends) now runs a rigorous Michelsen TPD stability analysis followed by
  a Successive-Substitution / second-order Gibbs phase split, replacing the
  previous more limited blind-flash handling that could misclassify two-phase
  mixture states as single-phase. This changes computed compositions,
  densities and the reported phase for some mixture states. A new ``MIXTURE_STABILITY_ALGORITHM``
  config key selects the algorithm (``1`` = Michelsen, the new default;
  ``0`` = the legacy Gernert et al. 2014 path).

* **He–Ar mixture results change (#3118).** Helium–argon (and the new
  helium–neon and neon–argon) mixtures now use the Tkaczuk et al. (2020)
  reducing parameters and departure function instead of the previous
  ideal-mixing assumption.

* **Inverse** ``HAPropsSI`` **solves reject out-of-range inputs (#3197).** A
  request with no physical solution — e.g. an enthalpy below the minimum
  humid-air enthalpy at the given humidity ratio — now raises an error.
  Before, the unbounded secant fallback returned its last, unconverged
  iterate as a plausible-looking temperature or humidity ratio.

* **Public C++ headers reorganized into an** ``include/CoolProp/`` **tier
  tree (GH #1280).** [BREAKING for C++ consumers, with back-compat shims.]
  The previously flat ``include/`` layout has been restructured into a
  namespaced tree rooted at ``include/CoolProp/``. The canonical include
  path for the primary API is now ``"CoolProp/CoolProp.h"`` (and
  ``"CoolProp/CoolPropLib.h"``, ``"CoolProp/AbstractState.h"``,
  ``"CoolProp/HumidAirProp.h"``, etc.). The tiers are: the top-level
  ``CoolProp/`` primary API; ``CoolProp/detail/`` (internal support);
  ``CoolProp/fluids/``, ``CoolProp/numerics/``, ``CoolProp/region/``,
  ``CoolProp/sbtl/``, ``CoolProp/svd/``, ``CoolProp/schemas/``,
  ``CoolProp/superancillary/``, ``CoolProp/plotting/`` and
  ``CoolProp/Backends/SVDSBTL/``.

  **Back-compat shims.** Every old flat path (``CoolProp.h``,
  ``AbstractState.h``, ``HumidAirProp.h``, ``MatrixMath.h``, …) still exists,
  but is now a one-line forwarding shim that ``#include``\ s the new location
  and emits a ``#pragma message`` on first include pointing at the canonical
  path. Existing C++ that includes the old paths keeps compiling unchanged; it
  just prints a deprecation notice. To silence the notices, compile with
  ``-DCOOLPROP_NO_DEPRECATED_HEADER_WARNINGS``. **The flat shims are slated for
  removal at v9** — migrate your includes before then.

  **Six headers were deleted outright** (no shim): ``miniz.h``,
  ``rapidjson_include.h``, ``crossplatform_shared_ptr.h``, ``Tests.h``,
  ``SpeedTest.h`` and ``TestObjects.h`` — internal third-party / compatibility
  wrappers with no public consumer (RapidJSON itself was removed) and test-only
  scaffolding that was never part of the shipped API.

  **What downstream C++ consumers must do.** Switch your includes from
  ``"CoolProp.h"`` (and friends) to ``"CoolProp/CoolProp.h"``. The install
  rules now ship the full ``include/CoolProp/`` tree (plus the flat shims), so
  a manual include of that directory gives usable include paths out of the box.
  Transitive dependencies exposed by the public headers: the ``fluids/``,
  ``numerics/`` and ``superancillary/`` tiers pull in **Eigen**, so Eigen must
  be on your include path if you include those tiers; and
  ``CoolProp/detail/strings.h`` includes **fmt** unless you compile with
  ``-DNO_FMTLIB``. (Boost is *not* required: the superancillary rootfinder is
  defined out-of-line in the compiled library.) (The generated database headers —
  ``*_JSON.h`` / ``*_CBOR.h`` — and the internal ``detail/json.h`` /
  ``detail/msgpack.h`` are intentionally *not* installed.) See PRs #3074,
  #3075 and #3078 (the #1280 phases), plus #3082
  (the related rapidjson / ``<filesystem>`` public-surface de-leak).

* **Build-system requirements (packagers).** Git submodules have been replaced
  by CPM.cmake, so a fresh configure now needs **network access** to fetch
  dependencies unless ``CPM_SOURCE_CACHE`` points at a populated cache. The
  minimum CMake is now **3.14** and a **C++17** compiler is required.

Contributors to this release (everyone with a merged PR since 7.2.0):
`ibell <https://github.com/ibell>`_, `henningjp <https://github.com/henningjp>`_, `andr1976 <https://github.com/andr1976>`_, `fwitte <https://github.com/fwitte>`_, `volkan-a <https://github.com/volkan-a>`_, `tobias-loew <https://github.com/tobias-loew>`_, `thorade <https://github.com/thorade>`_, `portyanikhin <https://github.com/portyanikhin>`_, `luzechao <https://github.com/luzechao>`_, `jakobreichert <https://github.com/jakobreichert>`_, `HaSchneider <https://github.com/HaSchneider>`_, `friederikeboehm <https://github.com/friederikeboehm>`_

Issues closed:

* `#2254 <https://github.com/CoolProp/CoolProp/issues/2254>`__ : CSharp wrapper folder missing from download location since version 6.4.2
* `#1674 <https://github.com/CoolProp/CoolProp/issues/1674>`__ : Make the SWIG-generated DLL have a language prefix
* `#2326 <https://github.com/CoolProp/CoolProp/issues/2326>`__ : EntryPointNotFound after upgrade to newest version
* `#2189 <https://github.com/CoolProp/CoolProp/issues/2189>`__ : CoolProp C++ High level interface
* `#2193 <https://github.com/CoolProp/CoolProp/issues/2193>`__ : Handle PowerPC builds transparently
* `#2194 <https://github.com/CoolProp/CoolProp/issues/2194>`__ : Fix the builds for Windows on ARM and ARM64
* `#2195 <https://github.com/CoolProp/CoolProp/issues/2195>`__ : Wrong enthalpy outputs for illegal quality inputs
* `#2209 <https://github.com/CoolProp/CoolProp/issues/2209>`__ : Problem with zero Psat for incompressible mixture
* `#2215 <https://github.com/CoolProp/CoolProp/issues/2215>`__ : request  for r513a
* `#2217 <https://github.com/CoolProp/CoolProp/issues/2217>`__ : CoolProp SimpleCompressionCycle not close due to numerical tolerance(?)
* `#2226 <https://github.com/CoolProp/CoolProp/issues/2226>`__ : first_two_phase_deriv function is not implemented in CoolpropLib.h.
* `#2244 <https://github.com/CoolProp/CoolProp/issues/2244>`__ : PropsSI failed ungracefully
* `#2255 <https://github.com/CoolProp/CoolProp/issues/2255>`__ : HAPropsSI("Twb","T",200+273.15,"W",0.2,"P",1000E3) gives wrong result
* `#2308 <https://github.com/CoolProp/CoolProp/issues/2308>`__ : Issue calculating molar fractions of every component out the biphase zone for a custom fluid modelled with AbstractState
* `#2332 <https://github.com/CoolProp/CoolProp/issues/2332>`__ : CO2  at 297.45 K
* `#2339 <https://github.com/CoolProp/CoolProp/issues/2339>`__ : Comment creer diagramme des phases avec Excel ?
* `#2360 <https://github.com/CoolProp/CoolProp/issues/2360>`__ : Negative vapor and unsteady liquid quality caluculation for Helium
* `#2379 <https://github.com/CoolProp/CoolProp/issues/2379>`__ : Mixtures in C#
* `#2380 <https://github.com/CoolProp/CoolProp/issues/2380>`__ : Cannot use CoolProp in Excel anymore because add-in is not signed
* `#2385 <https://github.com/CoolProp/CoolProp/issues/2385>`__ : R1336mzz(Z) fluid
* `#2391 <https://github.com/CoolProp/CoolProp/issues/2391>`__ : CoolProp.dll has no versionnumber
* `#2417 <https://github.com/CoolProp/CoolProp/issues/2417>`__ : PropsSI array argument functionality gives unexpected results for arrays of length 1 or 0
* `#2427 <https://github.com/CoolProp/CoolProp/issues/2427>`__ : web site documentation for mixtures
* `#2433 <https://github.com/CoolProp/CoolProp/issues/2433>`__ : Mass fraction of saturated lithium bromide solution calculation question
* `#2434 <https://github.com/CoolProp/CoolProp/issues/2434>`__ : Discrepancy Between CoolProp DLL and Online Calculator Outputs
* `#2461 <https://github.com/CoolProp/CoolProp/issues/2461>`__ : Problem with displaying enthalpy diagram
* `#2533 <https://github.com/CoolProp/CoolProp/issues/2533>`__ : Official support for conda-forge
* `#2586 <https://github.com/CoolProp/CoolProp/issues/2586>`__ : Consistency issue when calculating enthalpy from entropy and density at dew line
* `#2602 <https://github.com/CoolProp/CoolProp/issues/2602>`__ : _crit needs to be synchronized with the superancillaries at load
* `#2654 <https://github.com/CoolProp/CoolProp/issues/2654>`__ : Github Release Tags missing?
* `#2655 <https://github.com/CoolProp/CoolProp/issues/2655>`__ : Wrappers need update.
* `#2658 <https://github.com/CoolProp/CoolProp/issues/2658>`__ : Data of Molar volume of saturated liquid water or ice (vbar_ws) [m^3/mol_H2O]
* `#2660 <https://github.com/CoolProp/CoolProp/issues/2660>`__ : Compatibility of CoolProp with MacBook Pro M4 chip
* `#2663 <https://github.com/CoolProp/CoolProp/issues/2663>`__ : Fluid mixtures not working for matlab wrapper
* `#2667 <https://github.com/CoolProp/CoolProp/issues/2667>`__ : MATLAB Wrapper
* `#2668 <https://github.com/CoolProp/CoolProp/issues/2668>`__ : Multithreaded Support with REFPROP Backend
* `#2670 <https://github.com/CoolProp/CoolProp/issues/2670>`__ : HAPropsSI with T_dp + R inputs returns 0 in v7.2.0 (worked in v6.3.0)
* `#2672 <https://github.com/CoolProp/CoolProp/issues/2672>`__ : REFPROP backend: mixture R1233zd(E) + Air cannot be loaded in CoolProp, while direct REFPROP calls work (with warning)
* `#2673 <https://github.com/CoolProp/CoolProp/issues/2673>`__ : DmassT and DmolarT inputs with Cubic backend not working in v7.2
* `#2680 <https://github.com/CoolProp/CoolProp/issues/2680>`__ : Address performance regression with superancillary functions
* `#2684 <https://github.com/CoolProp/CoolProp/issues/2684>`__ : DLL load failed while importing CoolProp
* `#2685 <https://github.com/CoolProp/CoolProp/issues/2685>`__ : CoolProp fails ungracefully when computing entropy through density+internal energy
* `#2691 <https://github.com/CoolProp/CoolProp/issues/2691>`__ : vcpkg port of coolprop out of date (6.4.3#3)
* `#2693 <https://github.com/CoolProp/CoolProp/issues/2693>`__ : PropsSImulti does not return _HUGE and does not trap Value Errors
* `#2694 <https://github.com/CoolProp/CoolProp/issues/2694>`__ : Download of REFPROP fails in CI build due to bad session key
* `#2696 <https://github.com/CoolProp/CoolProp/issues/2696>`__ : Issue template not being used since Nov. 2024
* `#2698 <https://github.com/CoolProp/CoolProp/issues/2698>`__ : Speed of sound shows numerical jump near vapor saturation line in two-phase HFRS model
* `#2701 <https://github.com/CoolProp/CoolProp/issues/2701>`__ : Equations Not Displaying on Ideal-Gas page of CoolProp.org
* `#2703 <https://github.com/CoolProp/CoolProp/issues/2703>`__ : HAPropsSI Patch (#2697) Created a Regression in the Docs/Workflows
* `#2711 <https://github.com/CoolProp/CoolProp/issues/2711>`__ : [ISSUE] Add table to docs with predefined mixtures
* `#2712 <https://github.com/CoolProp/CoolProp/issues/2712>`__ : [ISSUE] Add predefined mixtures from ASHRAE 2026 standard 34
* `#2714 <https://github.com/CoolProp/CoolProp/issues/2714>`__ : [ISSUE] Add Chlorine EOS
* `#2717 <https://github.com/CoolProp/CoolProp/issues/2717>`__ : [ISSUE] Get coverity to dump its output during build
* `#2718 <https://github.com/CoolProp/CoolProp/issues/2718>`__ : [ISSUE] Further speedup to caching
* `#2721 <https://github.com/CoolProp/CoolProp/issues/2721>`__ : [ISSUE] Implement reference refrigerant mixture models from JPCRD
* `#2724 <https://github.com/CoolProp/CoolProp/issues/2724>`__ : [ISSUE] Clang-format CI Misbehaving (silently) on Remote PRs
* `#2726 <https://github.com/CoolProp/CoolProp/issues/2726>`__ : [FEAT] Add even more mixture models
* `#2727 <https://github.com/CoolProp/CoolProp/issues/2727>`__ : Generate SUPERANCILLARY for R1234yf Lemmon-IJT-2022 EOS
* `#2738 <https://github.com/CoolProp/CoolProp/issues/2738>`__ : Critical density CO2
* `#2739 <https://github.com/CoolProp/CoolProp/issues/2739>`__ : [FEAT] Add superancillaries for cubic EOS
* `#2740 <https://github.com/CoolProp/CoolProp/issues/2740>`__ : [ISSUE] Mathematica won't build under new CMake Package Manager (CPM)
* `#2742 <https://github.com/CoolProp/CoolProp/issues/2742>`__ : Update cubic EOS coefficients
* `#2751 <https://github.com/CoolProp/CoolProp/issues/2751>`__ : Enforce clang-format
* `#2754 <https://github.com/CoolProp/CoolProp/issues/2754>`__ : Investigate the inclusion of teqp in CoolProp
* `#2755 <https://github.com/CoolProp/CoolProp/issues/2755>`__ : [ISSUE] Chlorine consistency plots are missing from docs
* `#2756 <https://github.com/CoolProp/CoolProp/issues/2756>`__ : [ISSUE] Wrong number of fluids in docs
* `#2762 <https://github.com/CoolProp/CoolProp/issues/2762>`__ : Tracking: bump fastchebpure pin after Akasaka/Lemmon EOS batch merges
* `#2763 <https://github.com/CoolProp/CoolProp/issues/2763>`__ : THF EOS (Fiedler et al. 2023): paper/FLD inconsistencies
* `#2764 <https://github.com/CoolProp/CoolProp/issues/2764>`__ : Propylene Glycol EOS (Eisenbach et al. 2021): critical-region instability
* `#2765 <https://github.com/CoolProp/CoolProp/issues/2765>`__ : R-1123 EOS (Akasaka et al., IJR 2020): Table 6 typo in Gaussian n_{14}
* `#2767 <https://github.com/CoolProp/CoolProp/issues/2767>`__ : Pure and mixture models in DOE report
* `#2769 <https://github.com/CoolProp/CoolProp/issues/2769>`__ : [ISSUE] CL2 does not precisely match REFPROP implementation
* `#2770 <https://github.com/CoolProp/CoolProp/issues/2770>`__ : HmolarQ calculation fails and rends AbstractState unstable
* `#2772 <https://github.com/CoolProp/CoolProp/issues/2772>`__ : Add at least one extended precision point for superancillaries to JSON
* `#2773 <https://github.com/CoolProp/CoolProp/issues/2773>`__ : [FEAT] Add means to specify which solution you want when multiple solutions are possible
* `#2774 <https://github.com/CoolProp/CoolProp/issues/2774>`__ : Move boost deps from archive to new repo
* `#2777 <https://github.com/CoolProp/CoolProp/issues/2777>`__ : fastchebpure: emit source_eos_hash in output/<fluid>_exps.json so CoolProp can verify SA freshness without git archaeology
* `#2779 <https://github.com/CoolProp/CoolProp/issues/2779>`__ : [ISSUE] eos_hash
* `#2787 <https://github.com/CoolProp/CoolProp/issues/2787>`__ : Fluid-library static init is not thread-safe (race during cold cache population)
* `#2815 <https://github.com/CoolProp/CoolProp/issues/2815>`__ : Dependabot should do actions too
* `#2825 <https://github.com/CoolProp/CoolProp/issues/2825>`__ : [ISSUE] CoolProp GUI: blank screen
* `#2828 <https://github.com/CoolProp/CoolProp/issues/2828>`__ : Windows Installer build: hashes.json decoding error from concurrent writes
* `#2830 <https://github.com/CoolProp/CoolProp/issues/2830>`__ : Doc builds are sometimes getting stuck in infinite loop
* `#2834 <https://github.com/CoolProp/CoolProp/issues/2834>`__ : Consider treating multi-valued saturation regions as an error in update() (follow-up to #2773)
* `#2869 <https://github.com/CoolProp/CoolProp/issues/2869>`__ : refactor: modernize-avoid-c-arrays — replace C arrays with std::array
* `#2870 <https://github.com/CoolProp/CoolProp/issues/2870>`__ : refactor: cppcoreguidelines-pro-type-vararg — replace remaining printf calls
* `#2871 <https://github.com/CoolProp/CoolProp/issues/2871>`__ : refactor: modernize-redundant-void-arg — drop (void) parameter lists
* `#2872 <https://github.com/CoolProp/CoolProp/issues/2872>`__ : refactor: modernize-make-shared — single-allocation shared_ptr construction
* `#2873 <https://github.com/CoolProp/CoolProp/issues/2873>`__ : refactor: bugprone-empty-catch — audit silent catch (...)  blocks
* `#2874 <https://github.com/CoolProp/CoolProp/issues/2874>`__ : refactor: cert-err58-cpp — static-init that can throw
* `#2885 <https://github.com/CoolProp/CoolProp/issues/2885>`__ : [ISSUE] Duplicated code at end of CoolPropLib.h in 7.2.0 shared_library SourceForge distribution
* `#2896 <https://github.com/CoolProp/CoolProp/issues/2896>`__ : R1132E should be R1132(E)
* `#2897 <https://github.com/CoolProp/CoolProp/issues/2897>`__ : Tabular methods should expose direct tabular evaluation
* `#2903 <https://github.com/CoolProp/CoolProp/issues/2903>`__ : CI contention on hashes.json
* `#2906 <https://github.com/CoolProp/CoolProp/issues/2906>`__ : HAPropsSI fails at T_wb = 0 °C across all RH (sub-freezing branch, #2690 follow-up)
* `#2913 <https://github.com/CoolProp/CoolProp/issues/2913>`__ : devdocs should only deploy on master
* `#2926 <https://github.com/CoolProp/CoolProp/issues/2926>`__ : clang-tidy sweep: actionable findings from files modified in the last month
* `#2973 <https://github.com/CoolProp/CoolProp/issues/2973>`__ : SVDSBTL: add DT-indexed surface to natively handle P(D, T) — supersedes BICUBIC inverter patching attempt (#1301)
* `#2988 <https://github.com/CoolProp/CoolProp/issues/2988>`__ : wheels not getting pushed to testpypi
* `#3168 <https://github.com/CoolProp/CoolProp/issues/3168>`__ : solve_michelsen returns grossly-unconverged two-phase splits for several mixture PT flashes
* `#3192 <https://github.com/CoolProp/CoolProp/issues/3192>`__ : [ISSUE] Mixture PQ-flash hard crashes with phase envelope branch

Pull requests merged:

* `#2664 <https://github.com/CoolProp/CoolProp/pull/2664>`__ : Expose comprehensive AbstractState functionality and enums to WASM
* `#2669 <https://github.com/CoolProp/CoolProp/pull/2669>`__ : Document MEX function usage for MATLAB
* `#2677 <https://github.com/CoolProp/CoolProp/pull/2677>`__ : VB .Net README Update [skip ci]
* `#2679 <https://github.com/CoolProp/CoolProp/pull/2679>`__ : Fix HAPropsSI with T_dp+R or W+R inputs when T is unknown (issue #2670)
* `#2681 <https://github.com/CoolProp/CoolProp/pull/2681>`__ : Fix superancillary performance: store as shared_ptr instead of optional
* `#2682 <https://github.com/CoolProp/CoolProp/pull/2682>`__ : Some Refactoring of the Mathcad Wrapper for code succinctness and readability
* `#2683 <https://github.com/CoolProp/CoolProp/pull/2683>`__ : Update mixture tables for R1234ze(E) [skip ci]
* `#2687 <https://github.com/CoolProp/CoolProp/pull/2687>`__ : Install updated README.md to SourceForge with Mathcad binaries [skip ci]
* `#2688 <https://github.com/CoolProp/CoolProp/pull/2688>`__ : C++17 modernization: remove shims, stdlib idioms, attributes, filesystem
* `#2689 <https://github.com/CoolProp/CoolProp/pull/2689>`__ : Remove unused heavy headers to improve compile times
* `#2692 <https://github.com/CoolProp/CoolProp/pull/2692>`__ : make _binary arrays constexpr and use string_view instead of string
* `#2695 <https://github.com/CoolProp/CoolProp/pull/2695>`__ : Add PhaseSI and PropsSImulti to Mathcad Wrapper
* `#2697 <https://github.com/CoolProp/CoolProp/pull/2697>`__ : Fix HAPropsSI T_db from T_wb + low RelHum failing for narrow pressure band (issue #2690)
* `#2699 <https://github.com/CoolProp/CoolProp/pull/2699>`__ : fix(ci): skip REFPROP build for fork PRs where secrets are unavailable
* `#2700 <https://github.com/CoolProp/CoolProp/pull/2700>`__ : chore(deps): update miniz 3.0.2 → 3.1.1
* `#2702 <https://github.com/CoolProp/CoolProp/pull/2702>`__ : Add $$ to equations on Ideal Gas web page [skip ci]
* `#2704 <https://github.com/CoolProp/CoolProp/pull/2704>`__ : Revert "Fix HAPropsSI T_db from T_wb + low RelHum failing for narrow pressure band (issue #2690) (#2697)"
* `#2705 <https://github.com/CoolProp/CoolProp/pull/2705>`__ : test(humid_air): add comprehensive validation test suite
* `#2707 <https://github.com/CoolProp/CoolProp/pull/2707>`__ : feat(docs): add interactive 3D molecule viewers to fluid pages
* `#2708 <https://github.com/CoolProp/CoolProp/pull/2708>`__ : fix(docs): resolve all doxygen warnings
* `#2709 <https://github.com/CoolProp/CoolProp/pull/2709>`__ : Add Predefined Mixture Helper Functions to Mathcad Wrapper
* `#2710 <https://github.com/CoolProp/CoolProp/pull/2710>`__ : Skip REFPROP tests when not available during CI
* `#2713 <https://github.com/CoolProp/CoolProp/pull/2713>`__ : Add some more predefined mixtures from ASHRAE 34
* `#2715 <https://github.com/CoolProp/CoolProp/pull/2715>`__ : feat(GUI): add native Tauri/React desktop GUI for CoolProp
* `#2716 <https://github.com/CoolProp/CoolProp/pull/2716>`__ : perf(humid_air): cache virial/alpha0 coefficients to eliminate redundant EOS calls (26× speedup)
* `#2719 <https://github.com/CoolProp/CoolProp/pull/2719>`__ : docs: add predefined mixtures table to Mixtures page
* `#2722 <https://github.com/CoolProp/CoolProp/pull/2722>`__ : Mathcad wrapper compliance with CoolProp CLANG-format
* `#2723 <https://github.com/CoolProp/CoolProp/pull/2723>`__ : Mathcad wrapper additional error trapping for PropsSImulti
* `#2725 <https://github.com/CoolProp/CoolProp/pull/2725>`__ : Add refrigerant mixture models (Bell-JPCRD-2022/2023) and update R-1234yf EOS
* `#2728 <https://github.com/CoolProp/CoolProp/pull/2728>`__ : build: replace git submodules with CPM.cmake
* `#2729 <https://github.com/CoolProp/CoolProp/pull/2729>`__ : feat: add Chlorine (Cl2) fundamental equation of state with superancillaries
* `#2730 <https://github.com/CoolProp/CoolProp/pull/2730>`__ : Use requests with retry adapter for PubChem 3D/2D SDF downloads
* `#2731 <https://github.com/CoolProp/CoolProp/pull/2731>`__ : fix: repair clang-format CI for fork PRs and push events
* `#2732 <https://github.com/CoolProp/CoolProp/pull/2732>`__ : Add helper routine for HAPropsSI error handling in Mathcad wrapper
* `#2733 <https://github.com/CoolProp/CoolProp/pull/2733>`__ : fix(build): replace CPM.cmake dev snapshot with v0.40.7 release
* `#2734 <https://github.com/CoolProp/CoolProp/pull/2734>`__ : fix(cmake): change CACHE LIST to CACHE STRING for app sources and include dirs
* `#2735 <https://github.com/CoolProp/CoolProp/pull/2735>`__ : fix(build): default CPM_SOURCE_CACHE to enable incremental builds
* `#2741 <https://github.com/CoolProp/CoolProp/pull/2741>`__ : fix(cmake): Update FindMathematica dependency to latest version
* `#2744 <https://github.com/CoolProp/CoolProp/pull/2744>`__ : feat(cubics): add Chebyshev superancillaries for SRK and Peng-Robinson EOS
* `#2745 <https://github.com/CoolProp/CoolProp/pull/2745>`__ : fix(cubics): replace rounded SRK/PR Omega coefficients with exact values
* `#2747 <https://github.com/CoolProp/CoolProp/pull/2747>`__ : Mathematica wrapper web page .rst touchups [skip ci]
* `#2748 <https://github.com/CoolProp/CoolProp/pull/2748>`__ : Add mixture models from Bell-JCED-2025 and Bell-IJT-2020
* `#2749 <https://github.com/CoolProp/CoolProp/pull/2749>`__ : test(plot): regenerate isoline test data for exact SRK/PR coefficients
* `#2750 <https://github.com/CoolProp/CoolProp/pull/2750>`__ : fix(flash): return rhomolar_critical from PT_flash at the critical point (#2738)
* `#2752 <https://github.com/CoolProp/CoolProp/pull/2752>`__ : Ignore the .cache dir
* `#2758 <https://github.com/CoolProp/CoolProp/pull/2758>`__ : docs(index): auto-generate pure fluid count on landing page
* `#2759 <https://github.com/CoolProp/CoolProp/pull/2759>`__ : fix(docs): regenerate consistency plots when fluids are added
* `#2760 <https://github.com/CoolProp/CoolProp/pull/2760>`__ : test(plot): tolerate cross-platform libm jitter in isoline value checks
* `#2766 <https://github.com/CoolProp/CoolProp/pull/2766>`__ : fix(bib): correct DOIs for Bell-JPCRD-2022 and Bell-JPCRD-2023
* `#2768 <https://github.com/CoolProp/CoolProp/pull/2768>`__ : Batch update: 10 multiparameter EOS (R-1224yd(Z), R-1132(E), THF, PG, vinyl chloride, R-1123, n-C4/C5/C6 F, R-1233zd(E) intl std)
* `#2771 <https://github.com/CoolProp/CoolProp/pull/2771>`__ : fix(chlorine): align CL2 EOS with REFPROP reference implementation
* `#2775 <https://github.com/CoolProp/CoolProp/pull/2775>`__ : build: fetch boost subset via CPM from CoolProp/boost-headers
* `#2776 <https://github.com/CoolProp/CoolProp/pull/2776>`__ : test(superanc): extended-precision check points + EOS-freshness hash (#2772)
* `#2780 <https://github.com/CoolProp/CoolProp/pull/2780>`__ : Add R-1130(E); update R-1243zf to 3rd-gen EOS; harmonize source_eos_hash
* `#2781 <https://github.com/CoolProp/CoolProp/pull/2781>`__ : feat: NIST IR 8570 mixture pairs + R-1336mzz(Z) pure fluid
* `#2782 <https://github.com/CoolProp/CoolProp/pull/2782>`__ : fix(R1336mzzZ): inject SUPERANCILLARY block to fix sat-T-to-Tc test
* `#2784 <https://github.com/CoolProp/CoolProp/pull/2784>`__ : fix(R1336mzzZ): refresh hs_anchor h/s and SUPERANCILLARY after a1/a2 change
* `#2786 <https://github.com/CoolProp/CoolProp/pull/2786>`__ : ci(clang-format): drop push triggers, run PR-only (CoolProp-2uw.1)
* `#2788 <https://github.com/CoolProp/CoolProp/pull/2788>`__ : ci: add .pre-commit-config.yaml with clang-format hook (CoolProp-2uw.3)
* `#2789 <https://github.com/CoolProp/CoolProp/pull/2789>`__ : build(cmake): always export compile_commands.json (CoolProp-2uw.7)
* `#2790 <https://github.com/CoolProp/CoolProp/pull/2790>`__ : ci: skip CI on beads-only commits via shared commit-msg hook
* `#2791 <https://github.com/CoolProp/CoolProp/pull/2791>`__ : build(cmake): add format and format-check targets (CoolProp-2uw.2)
* `#2792 <https://github.com/CoolProp/CoolProp/pull/2792>`__ : ci: re-enable cppcheck as warning-only artifact (CoolProp-2uw.8)
* `#2793 <https://github.com/CoolProp/CoolProp/pull/2793>`__ : ci(codeql): run on PRs + master, bump to v3 actions (CoolProp-2uw.9)
* `#2794 <https://github.com/CoolProp/CoolProp/pull/2794>`__ : ci(coverity): schedule-only + dump JSON defects (CoolProp-2uw.10, closes #2717)
* `#2796 <https://github.com/CoolProp/CoolProp/pull/2796>`__ : docs: contributor code-quality workflow (CoolProp-2uw.4)
* `#2797 <https://github.com/CoolProp/CoolProp/pull/2797>`__ : ci: add IWYU report job as warning-only artifact (CoolProp-2uw.11)
* `#2798 <https://github.com/CoolProp/CoolProp/pull/2798>`__ : ci: add diff-only clang-tidy workflow on PRs (CoolProp-2uw.5)
* `#2799 <https://github.com/CoolProp/CoolProp/pull/2799>`__ : ci: add manual-stage clang-tidy pre-commit hook (CoolProp-2uw.6)
* `#2800 <https://github.com/CoolProp/CoolProp/pull/2800>`__ : fix: thread-safe lazy initialization of fluid libraries
* `#2801 <https://github.com/CoolProp/CoolProp/pull/2801>`__ : ci(clang-tidy): document informational-by-design
* `#2802 <https://github.com/CoolProp/CoolProp/pull/2802>`__ : ci(clang-tidy): switch to high-signal whitelist (CoolProp-2uw)
* `#2803 <https://github.com/CoolProp/CoolProp/pull/2803>`__ : style: whole-repo clang-format pass over src/ + include/ (CoolProp-2uw.12)
* `#2804 <https://github.com/CoolProp/CoolProp/pull/2804>`__ : chore: add .git-blame-ignore-revs for the whole-repo reformat (CoolProp-2uw.12)
* `#2805 <https://github.com/CoolProp/CoolProp/pull/2805>`__ : refactor: apply safe clang-tidy --fix passes (CoolProp-2uw.13, part 1)
* `#2806 <https://github.com/CoolProp/CoolProp/pull/2806>`__ : fix(cmake): IWYU wiring fires for both Main creation paths
* `#2807 <https://github.com/CoolProp/CoolProp/pull/2807>`__ : chore: blame-revs append + clang-tidy MathHeader (CoolProp-2uw.13b)
* `#2808 <https://github.com/CoolProp/CoolProp/pull/2808>`__ : refactor: cppcoreguidelines-init-variables --fix pass (CoolProp-2uw.13 part 2)
* `#2809 <https://github.com/CoolProp/CoolProp/pull/2809>`__ : chore: blame-ignore #2808 init-variables fix pass (CoolProp-2uw.13c)
* `#2810 <https://github.com/CoolProp/CoolProp/pull/2810>`__ : refactor: IWYU pass — drop 28 unused std-library includes (build speed)
* `#2814 <https://github.com/CoolProp/CoolProp/pull/2814>`__ : Expand Mathcad Wrapper Documentation [skip ci]
* `#2816 <https://github.com/CoolProp/CoolProp/pull/2816>`__ : build(deps): bump vite/vitest, override protocol-buffers-schema (combines #2811-2813)
* `#2817 <https://github.com/CoolProp/CoolProp/pull/2817>`__ : ci: enable Dependabot version updates for GitHub Actions
* `#2824 <https://github.com/CoolProp/CoolProp/pull/2824>`__ : ci(GUI): consolidate per-OS releases into one draft (idempotent release job)
* `#2826 <https://github.com/CoolProp/CoolProp/pull/2826>`__ : fix(GUI): unwrap react-plotly.js CJS default — fixes blank window on all platforms
* `#2827 <https://github.com/CoolProp/CoolProp/pull/2827>`__ : build(deps): bump Eigen 3.4.0 → 5.0.1
* `#2831 <https://github.com/CoolProp/CoolProp/pull/2831>`__ : fix(HumidAirProp): per-thread Water/Air backends via thread_local
* `#2832 <https://github.com/CoolProp/CoolProp/pull/2832>`__ : docs(pubchem): commit SDF cache + manifest-based freshness check
* `#2833 <https://github.com/CoolProp/CoolProp/pull/2833>`__ : fix(build): atomic dev/hashes.json write — fixes Windows installer race (#2828)
* `#2835 <https://github.com/CoolProp/CoolProp/pull/2835>`__ : feat(saturation): branch-selecting HQ/SQ/DQ flashes via guess.T (#2773)
* `#2837 <https://github.com/CoolProp/CoolProp/pull/2837>`__ : ci: deprecate Coverity Scan in favor of CodeQL + cppcheck
* `#2840 <https://github.com/CoolProp/CoolProp/pull/2840>`__ : Add Qmass (mass-basis vapor quality) support across CoolProp backends
* `#2841 <https://github.com/CoolProp/CoolProp/pull/2841>`__ : fix(cubic): add missing override on SRK/PR backend methods
* `#2842 <https://github.com/CoolProp/CoolProp/pull/2842>`__ : ci(clang-format): pin CI version via uvx to match pre-commit hook
* `#2843 <https://github.com/CoolProp/CoolProp/pull/2843>`__ : build(deps): cargo update — drop vulnerable rand 0.7.3/0.8.5 (Dependabot #8)
* `#2845 <https://github.com/CoolProp/CoolProp/pull/2845>`__ : ci(codeql): exclude vendored sources via paths-ignore config
* `#2846 <https://github.com/CoolProp/CoolProp/pull/2846>`__ : fix(pcsaft): widen num_sites multiply to size_t (CodeQL int-overflow)
* `#2847 <https://github.com/CoolProp/CoolProp/pull/2847>`__ : chore: retire generate_meta_info.py to .py.txt (orphan; closes 2 CodeQL jinja2 alerts)
* `#2848 <https://github.com/CoolProp/CoolProp/pull/2848>`__ : fix(plots): silence CodeQL uninitialized-locals in Plots/Common.py
* `#2849 <https://github.com/CoolProp/CoolProp/pull/2849>`__ : fix(cppcheck): four real bugs / suppressions across src/
* `#2850 <https://github.com/CoolProp/CoolProp/pull/2850>`__ : fix(HEOS): change_EOS throws on unknown EOS name (#1703)
* `#2851 <https://github.com/CoolProp/CoolProp/pull/2851>`__ : fix(HEOS): correct first_saturation_deriv for mixtures (#2091)
* `#2852 <https://github.com/CoolProp/CoolProp/pull/2852>`__ : fix(ancillaries): return NaN above the reducing T instead of UB / SIGFPE (#1611)
* `#2853 <https://github.com/CoolProp/CoolProp/pull/2853>`__ : fix(PropsSI): handle length-0 and length-1 array inputs (#2417)
* `#2854 <https://github.com/CoolProp/CoolProp/pull/2854>`__ : fix(INCOMP): throw a clean error for molar properties (#1908)
* `#2855 <https://github.com/CoolProp/CoolProp/pull/2855>`__ : fix(thread-safety): make deriv_counter atomic (#2844 race 1)
* `#2856 <https://github.com/CoolProp/CoolProp/pull/2856>`__ : test(water): regression tests for fixed flash bugs (#2079, #1730)
* `#2857 <https://github.com/CoolProp/CoolProp/pull/2857>`__ : fix(HEOS): re-evaluate alphar at converged T in HSU_D_flash (#1907)
* `#2858 <https://github.com/CoolProp/CoolProp/pull/2858>`__ : fix(PCSAFT): align gibbsmolar_residual with g_res = h_res - T*s_res (#1943)
* `#2859 <https://github.com/CoolProp/CoolProp/pull/2859>`__ : fix(HumidAir): Twb solver no longer brackets above Tsat(p) (#2255)
* `#2860 <https://github.com/CoolProp/CoolProp/pull/2860>`__ : fix(HEOS): validate Q before mutating state in update() (#2195)
* `#2861 <https://github.com/CoolProp/CoolProp/pull/2861>`__ : fix(INCOMP): psat throws below TminPsat instead of returning 0 silently (#2209)
* `#2862 <https://github.com/CoolProp/CoolProp/pull/2862>`__ : test(water): pin sub-zero water phase behaviour (#1098)
* `#2863 <https://github.com/CoolProp/CoolProp/pull/2863>`__ : build(MSVC): embed VERSIONINFO in CoolProp.dll (#2391)
* `#2864 <https://github.com/CoolProp/CoolProp/pull/2864>`__ : test: regression pins for fixed bugs (#2244, #2461)
* `#2865 <https://github.com/CoolProp/CoolProp/pull/2865>`__ : fix(REFPROP): DmolarSmolar honours imposed phase via DSFL1 (#2042)
* `#2866 <https://github.com/CoolProp/CoolProp/pull/2866>`__ : fix(REFPROP): wire DmassQ / DmolarQ inputs through DQFL2 (#1845)
* `#2875 <https://github.com/CoolProp/CoolProp/pull/2875>`__ : refactor(modernize-make-shared): single-allocation shared_ptr (#2872)
* `#2876 <https://github.com/CoolProp/CoolProp/pull/2876>`__ : refactor(vararg): replace direct printf/fprintf with iostream + format (#2870)
* `#2877 <https://github.com/CoolProp/CoolProp/pull/2877>`__ : refactor(modernize-avoid-c-arrays): convert local char arrays to std::array (#2869)
* `#2878 <https://github.com/CoolProp/CoolProp/pull/2878>`__ : fix(ci): use pull_request.head.sha for clang-format diff
* `#2886 <https://github.com/CoolProp/CoolProp/pull/2886>`__ : refactor(modernize-redundant-void-arg): drop (void) parameter lists (#2871)
* `#2887 <https://github.com/CoolProp/CoolProp/pull/2887>`__ : refactor(cert-err58-cpp): NOLINT static-init that may throw (#2874)
* `#2888 <https://github.com/CoolProp/CoolProp/pull/2888>`__ : fix(HEOS): mole_fractions_liquid/vapor reject single-phase states (#2308)
* `#2889 <https://github.com/CoolProp/CoolProp/pull/2889>`__ : feat(python): expose AbstractState::Qmass on Python interface
* `#2890 <https://github.com/CoolProp/CoolProp/pull/2890>`__ : ci(python): add PIP_RETRIES/PIP_TIMEOUT for cibw pip-install flakes
* `#2891 <https://github.com/CoolProp/CoolProp/pull/2891>`__ : fix(tabular): validate cell after sat-curve bump (BICUBIC PT segfault, #1950)
* `#2894 <https://github.com/CoolProp/CoolProp/pull/2894>`__ : feat(tabular): TABULAR_NX/NY config keys for grid resolution
* `#2895 <https://github.com/CoolProp/CoolProp/pull/2895>`__ : Fix equations and typos in MathcadWrappers documentation [skip ci]
* `#2904 <https://github.com/CoolProp/CoolProp/pull/2904>`__ : fix(fluids): rename R1132E to R1132(E); add R-1132E, R-1132(E) aliases (#2896)
* `#2905 <https://github.com/CoolProp/CoolProp/pull/2905>`__ : fix(build): retry hashes.json swap on Windows PermissionError (#2903)
* `#2907 <https://github.com/CoolProp/CoolProp/pull/2907>`__ : fix(HumidAir): T_db from (T_wb, RelHum, P) at low RH (#2690 modes B+C)
* `#2909 <https://github.com/CoolProp/CoolProp/pull/2909>`__ : fix(cmake): fetch Eigen via tarball to avoid Windows clone flakes
* `#2910 <https://github.com/CoolProp/CoolProp/pull/2910>`__ : ci(GUI): poll screenshot render check instead of fixed sleep
* `#2911 <https://github.com/CoolProp/CoolProp/pull/2911>`__ : ci: consolidate dev_* checks + gate wheel matrix on PRs
* `#2912 <https://github.com/CoolProp/CoolProp/pull/2912>`__ : fix(docs): pin 3Dmol.js download to jsDelivr CDN
* `#2914 <https://github.com/CoolProp/CoolProp/pull/2914>`__ : feat(svd,region): generic 2D rank-r SVD + curve-bounded region atlas
* `#2915 <https://github.com/CoolProp/CoolProp/pull/2915>`__ : feat(svd-2a): C++ multi-fluid SVD ρ(h,p) end-to-end validation harness
* `#2916 <https://github.com/CoolProp/CoolProp/pull/2916>`__ : fix(HEOS): RAII clear of imposed iphase_gas in HSU_D_flash::solver_resid
* `#2917 <https://github.com/CoolProp/CoolProp/pull/2917>`__ : feat(sbtl): SVDSurface adapter library + msgpack persistence (Phase 2b)
* `#2918 <https://github.com/CoolProp/CoolProp/pull/2918>`__ : ci(devdocs): drop pull_request trigger so devdocs deploys only on master
* `#2919 <https://github.com/CoolProp/CoolProp/pull/2919>`__ : feat(svdsbtl): SVDSBTL_BACKEND — full Phase 2c (backend + benchmark)
* `#2920 <https://github.com/CoolProp/CoolProp/pull/2920>`__ : feat(AbstractState): cache-bypassing batch fast_evaluate (Tabular + IF97)
* `#2921 <https://github.com/CoolProp/CoolProp/pull/2921>`__ : fix(region,clenshaw): drop redundant >= 1 + break in unsigned loop (CodeQL #3512)
* `#2922 <https://github.com/CoolProp/CoolProp/pull/2922>`__ : feat(svdsbtl): require explicit source-of-truth backend (HEOS/REFPROP/IF97)
* `#2923 <https://github.com/CoolProp/CoolProp/pull/2923>`__ : fix(if97): clear() must flush full cache; SVDSBTL viscosity + auto-conformance docs
* `#2924 <https://github.com/CoolProp/CoolProp/pull/2924>`__ : fix(cubic): pure-fluid DmolarT/DmassT via superancillary phase bracketing
* `#2925 <https://github.com/CoolProp/CoolProp/pull/2925>`__ : perf(HEOS): trim DHSU_T_flash imposed-phase overhead (#2718)
* `#2927 <https://github.com/CoolProp/CoolProp/pull/2927>`__ : Generic backend options via factory-string JSON (PR A — infrastructure)
* `#2928 <https://github.com/CoolProp/CoolProp/pull/2928>`__ : SVDSBTL opts in to factory-string options (PR B — schema + cache key)
* `#2929 <https://github.com/CoolProp/CoolProp/pull/2929>`__ : SVDSBTL critical-patch HEOS-fallback routing (PR C)
* `#2934 <https://github.com/CoolProp/CoolProp/pull/2934>`__ : feat(svdsbtl): Chebyshev η + Newton-refined IF97 + ε-band phase-pin
* `#2936 <https://github.com/CoolProp/CoolProp/pull/2936>`__ : test(svdsbtl): fix cache_present_for to match actual cache filenames
* `#2937 <https://github.com/CoolProp/CoolProp/pull/2937>`__ : ci(test_catch2): cache ~/.CoolProp/SVDTables across runs
* `#2938 <https://github.com/CoolProp/CoolProp/pull/2938>`__ : feat(svdsbtl): split SUPER at IF97 R2/R3 boundary + fix R3 sampling
* `#2940 <https://github.com/CoolProp/CoolProp/pull/2940>`__ : feat(svdsbtl): R1/R3 atlas split + TOMS748 h-inversion (combines reverted #2939 + #2940)
* `#2941 <https://github.com/CoolProp/CoolProp/pull/2941>`__ : docs(IF97): Python timing-profile script + figure for IF97 / HEOS / SVDSBTL
* `#2942 <https://github.com/CoolProp/CoolProp/pull/2942>`__ : feat(fast_evaluate): batch path for SVDSBTL + dome Q-blend for IF97/SVDSBTL
* `#2943 <https://github.com/CoolProp/CoolProp/pull/2943>`__ : fix(svdsbtl,docs): block SVDSBTL from PropsSI + speed up IF97Conformance.py ~3000x
* `#2944 <https://github.com/CoolProp/CoolProp/pull/2944>`__ : perf(svdsbtl): batched fast_evaluate — share locate+basis across surface outputs
* `#2945 <https://github.com/CoolProp/CoolProp/pull/2945>`__ : test(svdsbtl): close REFPROP-source coverage gaps (zx1)
* `#2946 <https://github.com/CoolProp/CoolProp/pull/2946>`__ : docs(svdsbtl,if97): new SVDSBTL page + restructure IF97 narrative (s60)
* `#2947 <https://github.com/CoolProp/CoolProp/pull/2947>`__ : feat(svdsbtl): auto-calibrate critical-patch bbox per fluid (5ni+dxd+229)
* `#2949 <https://github.com/CoolProp/CoolProp/pull/2949>`__ : fix(svdsbtl): skip patch polish for two-phase points
* `#2950 <https://github.com/CoolProp/CoolProp/pull/2950>`__ : test(svdsbtl): relax Q bit-exact compare to Approx for REFPROP fast_evaluate
* `#2951 <https://github.com/CoolProp/CoolProp/pull/2951>`__ : feat(svdsbtl): SuperAncillary-backed sat boundaries (CoolProp-8vg)
* `#2952 <https://github.com/CoolProp/CoolProp/pull/2952>`__ : feat(svdsbtl): fast eval surrogate for atlas curve_contains (~28% sub-critical speedup)
* `#2953 <https://github.com/CoolProp/CoolProp/pull/2953>`__ : feat(svdsbtl): parallel per-cell HEOS sampling during table build (CoolProp-43h)
* `#2954 <https://github.com/CoolProp/CoolProp/pull/2954>`__ : feat(ci): dev/ci/preflight.sh single-script pre-push gate (CoolProp-6r6)
* `#2955 <https://github.com/CoolProp/CoolProp/pull/2955>`__ : feat(ci): preflight clang-tidy works on macOS (per #2926)
* `#2956 <https://github.com/CoolProp/CoolProp/pull/2956>`__ : feat(ci): preflight gates on signal-filtered clang-tidy + code-reviewer banner (CoolProp-y51)
* `#2957 <https://github.com/CoolProp/CoolProp/pull/2957>`__ : feat(svdsbtl): extend SVDSBTL&IF97 coverage to IAPWS R5 (CoolProp-pd6)
* `#2958 <https://github.com/CoolProp/CoolProp/pull/2958>`__ : docs(if97-conformance): dense-knot R1/R3 isotherm + PDF emission + download link
* `#2959 <https://github.com/CoolProp/CoolProp/pull/2959>`__ : docs(svdsbtl): correct 19 doc bugs uncovered by audit (CoolProp-fhp)
* `#2960 <https://github.com/CoolProp/CoolProp/pull/2960>`__ : docs(if97,svdsbtl): correct 12 claims uncovered by IF97 audit
* `#2961 <https://github.com/CoolProp/CoolProp/pull/2961>`__ : feat(svdsbtl): implement ALTERNATIVE_SVDTABLES_DIRECTORY config key (CoolProp-fhp)
* `#2962 <https://github.com/CoolProp/CoolProp/pull/2962>`__ : fix(if97): correct n5 typo in R2/R3 boundary classifier (CoolProp-6zl)
* `#2963 <https://github.com/CoolProp/CoolProp/pull/2963>`__ : fix(svdsbtl): atomic write-temp + rename for cache files (CoolProp-4no.2)
* `#2964 <https://github.com/CoolProp/CoolProp/pull/2964>`__ : docs(svdsbtl): interactive SVDSBTL-vs-HEOS validation page (CoolProp-4no.4)
* `#2965 <https://github.com/CoolProp/CoolProp/pull/2965>`__ : feat(svdsbtl): SaturationSurrogate cubic-spline cache for REFPROP source (CoolProp-077)
* `#2966 <https://github.com/CoolProp/CoolProp/pull/2966>`__ : fix(svdsbtl): gate ``polish_patch_state_`` to IF97 source only
* `#2967 <https://github.com/CoolProp/CoolProp/pull/2967>`__ : feat(svdsbtl): NC near-critical sub-regions with POWER(β=1/3) axis (CoolProp-4u9)
* `#2968 <https://github.com/CoolProp/CoolProp/pull/2968>`__ : feat(dev): SVDSBTL per-region sizing harness (CoolProp-6oe)
* `#2970 <https://github.com/CoolProp/CoolProp/pull/2970>`__ : fix(wasm): pin emsdk to CI sha + add mixture set_mole_fractions test
* `#2971 <https://github.com/CoolProp/CoolProp/pull/2971>`__ : feat(wasm): complete enum binding coverage + binding-surface gaps + tests
* `#2974 <https://github.com/CoolProp/CoolProp/pull/2974>`__ : fix(wasm): bypass register_optional<T> template to preserve _embind_register_optional import
* `#2976 <https://github.com/CoolProp/CoolProp/pull/2976>`__ : refactor(clang-tidy): modernize-use-override sweep (CoolProp-7ue)
* `#2977 <https://github.com/CoolProp/CoolProp/pull/2977>`__ : feat(wasm)!: native JS arrays via emscripten::val (replaces VectorDouble)
* `#2978 <https://github.com/CoolProp/CoolProp/pull/2978>`__ : refactor: clang-tidy bug-finder batch (CoolProp-m1q, #2926)
* `#2979 <https://github.com/CoolProp/CoolProp/pull/2979>`__ : fix(tests): per-PID tmpdir suffix on Catch2 fixtures (CoolProp-8ft, CoolProp-3t8)
* `#2980 <https://github.com/CoolProp/CoolProp/pull/2980>`__ : refactor: clang-tidy perf sweep + virtual-in-ctor + float-loops (CoolProp-kig, #2926)
* `#2981 <https://github.com/CoolProp/CoolProp/pull/2981>`__ : refactor(headers): break two header layering violations (CoolProp-6c1)
* `#2983 <https://github.com/CoolProp/CoolProp/pull/2983>`__ : refactor(clang-tidy): annotate documented silent catches in CoolPropLib batch APIs (#2873)
* `#2985 <https://github.com/CoolProp/CoolProp/pull/2985>`__ : refactor(clang-tidy): behaviour-preserving modernize sweep of CoolPropLib.cpp (CoolProp-jtl)
* `#2986 <https://github.com/CoolProp/CoolProp/pull/2986>`__ : fix(HumidAir): reject wet-bulb inputs in the water triple-point gap (#2906)
* `#2989 <https://github.com/CoolProp/CoolProp/pull/2989>`__ : ci: cancel superseded runs to cut CI backlog (concurrency groups)
* `#2990 <https://github.com/CoolProp/CoolProp/pull/2990>`__ : feat(REFPROP): saturated-state props + saturation/two-phase derivatives (#2013, supersedes #2016)
* `#2992 <https://github.com/CoolProp/CoolProp/pull/2992>`__ : refactor(svdsbtl): use IF97::Region23_p for B23 boundary, drop local copy
* `#2993 <https://github.com/CoolProp/CoolProp/pull/2993>`__ : fix(ci): publish unique TestPyPI wheel versions (#2988)
* `#2994 <https://github.com/CoolProp/CoolProp/pull/2994>`__ : docs: fix RST escaping and formatting issues in Web docs
* `#2995 <https://github.com/CoolProp/CoolProp/pull/2995>`__ : Superancillary happy-path for the D+{H,S,U} flashes (HEOS)
* `#2996 <https://github.com/CoolProp/CoolProp/pull/2996>`__ : ci: cancel a merged PR's in-flight CI runs
* `#2997 <https://github.com/CoolProp/CoolProp/pull/2997>`__ : style: clang-format whole codebase (pinned 18.1.8) [skip ci]
* `#2998 <https://github.com/CoolProp/CoolProp/pull/2998>`__ : ci(asan): drop detect_stack_use_after_return + add 90-min timeout (CoolProp-xuu)
* `#2999 <https://github.com/CoolProp/CoolProp/pull/2999>`__ : Superancillary happy-path for the H,S flash
* `#3000 <https://github.com/CoolProp/CoolProp/pull/3000>`__ : Correct D+{H,S,U} round-trip for sub-triple-point compressed liquid
* `#3001 <https://github.com/CoolProp/CoolProp/pull/3001>`__ : feat(plots/docs): consistency-plot failure reporting, per-panel timing, REFPROP support
* `#3003 <https://github.com/CoolProp/CoolProp/pull/3003>`__ : docs(virial): exact-virials/Axy derivations, plans & beads (#2991) [skip ci]
* `#3006 <https://github.com/CoolProp/CoolProp/pull/3006>`__ : fix(REFPROP): honor melting-line bound sentinels in calc_melting_line
* `#3009 <https://github.com/CoolProp/CoolProp/pull/3009>`__ : fix(HumidAir): drop a spurious 1e6 factor in the vbar_ws ice branch (#2657)
* `#3011 <https://github.com/CoolProp/CoolProp/pull/3011>`__ : fix(REFPROP): preserve the SATTP saturation pressure in the QT flash (#2671)
* `#3016 <https://github.com/CoolProp/CoolProp/pull/3016>`__ : fix: mask floating-point exceptions at the C-interface entry points
* `#3022 <https://github.com/CoolProp/CoolProp/pull/3022>`__ : fix: extend HEOS two-phase awareness to chemical_potential and fugacity_coefficient (follow-up to #2345)
* `#3026 <https://github.com/CoolProp/CoolProp/pull/3026>`__ : Multicomponent TP-flash: Michelsen stability analysis + phase-split for the Cubic and HEOS backends (changes mixture results / phase(); adds MIXTURE_STABILITY_ALGORITHM)
* `#3029 <https://github.com/CoolProp/CoolProp/pull/3029>`__ : fix: MPG2 incompressible viscosity was 10x too small (#1374)
* `#3031 <https://github.com/CoolProp/CoolProp/pull/3031>`__ : fix: HEOS melting-line PT guards honor DONT_CHECK_PROPERTY_LIMITS (#1936)
* `#3033 <https://github.com/CoolProp/CoolProp/pull/3033>`__ : Melting-line caloric seeding for the cold-compressed-liquid H,S flash
* `#3034 <https://github.com/CoolProp/CoolProp/pull/3034>`__ : perf: direct-EOS cache-bypass on warm probes in HSU_P_flash_singlephase_Brent
* `#3036 <https://github.com/CoolProp/CoolProp/pull/3036>`__ : Add the D2O (heavy water) melting-line ancillary (Herrig et al. 2018)
* `#3041 <https://github.com/CoolProp/CoolProp/pull/3041>`__ : fix: GERG-2008 / ExponentialDepartureFunction now calls phi.finish()
* `#3042 <https://github.com/CoolProp/CoolProp/pull/3042>`__ : feat(python): ship PEP 561 type stubs (CoolProp.pyi) for the Cython wrapper
* `#3081 <https://github.com/CoolProp/CoolProp/pull/3081>`__ : fix(REFPROP): correct the SATP phase flag / pressure / density in the PQ saturation fallback (GH #1502)
* `#3110 <https://github.com/CoolProp/CoolProp/pull/3110>`__ : feat(python): ship PEP 561 type stubs for the v8 wheel via nanobind stubgen
* `#3118 <https://github.com/CoolProp/CoolProp/pull/3118>`__ : feat(mixtures): add Tkaczuk et al. (2020) He-Ne, He-Ar, Ne-Ar cryogenic models (changes He-Ar results)
* `#3127 <https://github.com/CoolProp/CoolProp/pull/3127>`__ : ci: match the SONAME-versioned libCoolProp.so.<ver> in the symbol-leak gate
* `#3130 <https://github.com/CoolProp/CoolProp/pull/3130>`__ : fix(ci): name TestPyPI dev builds X.Y.Z.dev<ts> not .post<ts>
* `#3141 <https://github.com/CoolProp/CoolProp/pull/3141>`__ : perf(transport): cache the ECS reference fluid instead of rebuilding it per call
* `#3146 <https://github.com/CoolProp/CoolProp/pull/3146>`__ : fix(core): make debug_level + error/warning string globals thread-safe (per-thread error strings)
* `#3137 <https://github.com/CoolProp/CoolProp/pull/3137>`__ : Mixture flash doc update
* `#3140 <https://github.com/CoolProp/CoolProp/pull/3140>`__ : fix(flash): select stable phase via Gibbs comparison in blind mixture single phase, fix the envelope guided two-phase path
* `#3148 <https://github.com/CoolProp/CoolProp/pull/3148>`__ : Mixture HSU_P flash + DHSU_T + HSU_D
* `#3170 <https://github.com/CoolProp/CoolProp/pull/3170>`__ : fix(flash): converge the Michelsen mixture PT phase-split solver (#3168)
* `#3174 <https://github.com/CoolProp/CoolProp/pull/3174>`__ : fix(flash): recover near-dew two-phase states misclassified as single-phase liquid (#3168)
* `#3187 <https://github.com/CoolProp/CoolProp/pull/3187>`__ : fix(flash): harden two-phase density solves in VLERoutines (overflow guard + density rollback)
* `#3196 <https://github.com/CoolProp/CoolProp/pull/3196>`__ : fix(flash): mixture PQ/QT two-phase flash with a built phase envelope — crash + non-convergence (#3192)
* `#3197 <https://github.com/CoolProp/CoolProp/pull/3197>`__ : fix(humidair): reject out-of-range HAPropsSI inverse inputs instead of returning a bogus value

7.2.0
-----

Highlights:

* Added support for python 3.14
* Modernized the build system to use scikit-build-core, and supports uv now too 
* Added methods for ideal gas properties
* More tweaks to iterative routines

Issues closed:

* `#2589 <https://github.com/CoolProp/CoolProp/issues/2589>`__ : Properties of Air as an Ideal Gas
* `#2622 <https://github.com/CoolProp/CoolProp/issues/2622>`__ : R123 1phase PY issue

Pull requests merged:

* `#2579 <https://github.com/CoolProp/CoolProp/pull/2579>`__ : Improvements to mixture pair management
* `#2624 <https://github.com/CoolProp/CoolProp/pull/2624>`__ : Add Windows Instructions and example for Fluent Wrapper
* `#2625 <https://github.com/CoolProp/CoolProp/pull/2625>`__ : Faster alpha0
* `#2626 <https://github.com/CoolProp/CoolProp/pull/2626>`__ : Add Ideal gas methods
* `#2627 <https://github.com/CoolProp/CoolProp/pull/2627>`__ : Add fallback method for density solver for bad EOS
* `#2628 <https://github.com/CoolProp/CoolProp/pull/2628>`__ : CI add InnoSetup
* `#2630 <https://github.com/CoolProp/CoolProp/pull/2630>`__ : Python 3.14 support?
* `#2631 <https://github.com/CoolProp/CoolProp/pull/2631>`__ : RST->MD
* `#2632 <https://github.com/CoolProp/CoolProp/pull/2632>`__ : Modernize Python build system to use scikit-build-core
* `#2633 <https://github.com/CoolProp/CoolProp/pull/2633>`__ : Fix header gen on windows



7.1.0
-----

Highlights:

* Fixed performance regression for P+{H,S,U} and T+{H,S,U,D} caused by copies being made of the superancillary data structures
* Flash routine tuning to improve robustness in the critical region

Issues closed:

* `#2491 <https://github.com/CoolProp/CoolProp/issues/2491>`__ : Xenon properties near the critical point
* `#2582 <https://github.com/CoolProp/CoolProp/issues/2582>`__ : ExternalMedia CoolProp C02 : error in TestBasePropertiesTranscritical.mo (same problem with Helium)
* `#2587 <https://github.com/CoolProp/CoolProp/issues/2587>`__ : Handling of comma in 1,2dichloroethane in CP.get_aliases in Python wrapper
* `#2588 <https://github.com/CoolProp/CoolProp/issues/2588>`__ : gitrevision missing in docs
* `#2591 <https://github.com/CoolProp/CoolProp/issues/2591>`__ : Performance regression for P, {D,H,S,U} in two-phase
* `#2592 <https://github.com/CoolProp/CoolProp/issues/2592>`__ : Performance regression for T, {H,S,U,D} when two-phase
* `#2594 <https://github.com/CoolProp/CoolProp/issues/2594>`__ : Low-level interface CO2 transcritical phase problem
* `#2598 <https://github.com/CoolProp/CoolProp/issues/2598>`__ : PhaseSI broken in v7
* `#2606 <https://github.com/CoolProp/CoolProp/issues/2606>`__ : Cannot use 'import.meta' outside a module (at coolprop.js:1:474)
* `#2612 <https://github.com/CoolProp/CoolProp/issues/2612>`__ : Debugger crashing when breakpoints are set on Python 3.13

Pull requests merged:

* `#2601 <https://github.com/CoolProp/CoolProp/pull/2601>`__ : Always recalculate the critical point to be consistent with the use (…
* `#2604 <https://github.com/CoolProp/CoolProp/pull/2604>`__ : Fix/docs gitrevision
* `#2613 <https://github.com/CoolProp/CoolProp/pull/2613>`__ : Disable profiling by default with flag to enable
* `#2619 <https://github.com/CoolProp/CoolProp/pull/2619>`__ : Fix consistency plots


7.0.0
-----

Highlights:

* [BREAKING] Added superancillary functions for all pure fluids with multiparameter EOS; see docs: https://coolprop.org/coolprop/SuperAncillary.html . Huge speedup for some properties!
* [BREAKING] Changed EOS for methanol to match that in REFPROP 
* Finally(!) got the Catch2 tests to all pass
* Update docs to use the pydata sphinx theme 
* Improvements and changes to javascript wrapping
* Moved docs to be hosted on GitHub Pages (fixed https issues)
* Update rapidjson to final commit to ensure all libraries use the same symbols

Issues closed:

* `#2350 <https://github.com/CoolProp/CoolProp/issues/2350>`__ : coolprop.org doesn't support HTTPS
* `#2395 <https://github.com/CoolProp/CoolProp/issues/2395>`__ : Helium saturation routine bug
* `#2409 <https://github.com/CoolProp/CoolProp/issues/2409>`__ : Can't open `https://coolprop.org` redirected to `https://.sourceforge.net/` end in "Site not found"
* `#2451 <https://github.com/CoolProp/CoolProp/issues/2451>`__ : Glitches with cyclopentane in CoolProp 6.6.0
* `#2484 <https://github.com/CoolProp/CoolProp/issues/2484>`__ : Catch2 workflow Fails on PRs and Pushes
* `#2512 <https://github.com/CoolProp/CoolProp/issues/2512>`__ : CoolProp fails to import when cadquery is imported first
* `#2535 <https://github.com/CoolProp/CoolProp/issues/2535>`__ : PC-SAFT test failures for electrolytes
* `#2536 <https://github.com/CoolProp/CoolProp/issues/2536>`__ : Script to generate test points for plotting
* `#2538 <https://github.com/CoolProp/CoolProp/issues/2538>`__ : Switch Methanol to the same EOS as in REFPROP
* `#2540 <https://github.com/CoolProp/CoolProp/issues/2540>`__ : use std::array for cache in Helmholtz terms
* `#2541 <https://github.com/CoolProp/CoolProp/issues/2541>`__ : A way to get required buffer size for `get_fluid_param_string`
* `#2546 <https://github.com/CoolProp/CoolProp/issues/2546>`__ : Restore asan tests action
* `#2558 <https://github.com/CoolProp/CoolProp/issues/2558>`__ : querying `Tau` and `Delta` from multicomponent models fails
* `#2559 <https://github.com/CoolProp/CoolProp/issues/2559>`__ : Logo missing for docs
* `#2563 <https://github.com/CoolProp/CoolProp/issues/2563>`__ : Switch universal gas constant to the final number
* `#2568 <https://github.com/CoolProp/CoolProp/issues/2568>`__ : Performance Regression in C# Bindings: HAPropsSI and Refrigerant PropsSI in 6.8.0/6.8.1dev
* `#2570 <https://github.com/CoolProp/CoolProp/issues/2570>`__ : Fire devdocs on every commit to main/master
* `#2571 <https://github.com/CoolProp/CoolProp/issues/2571>`__ : Profile AbstractState construction and add ENVVAR to disable superancillary entirely

Pull requests merged:

* `#2511 <https://github.com/CoolProp/CoolProp/pull/2511>`__ : Superancillaries for pure fluids
* `#2544 <https://github.com/CoolProp/CoolProp/pull/2544>`__ : Implement the array-based caching in AbstractState.
* `#2548 <https://github.com/CoolProp/CoolProp/pull/2548>`__ : Add an action to run asan
* `#2551 <https://github.com/CoolProp/CoolProp/pull/2551>`__ : Modernize (and test!) embind wrapping for Javascript
* `#2562 <https://github.com/CoolProp/CoolProp/pull/2562>`__ : Switch to pydata theme
* `#2580 <https://github.com/CoolProp/CoolProp/pull/2580>`__ : Export additional JavaScript functions
* `#2585 <https://github.com/CoolProp/CoolProp/pull/2585>`__ : Update rapidjson to latest trunk to align with python-rapidjson

6.8.0
-----

Highlights:

* Implement the `COOLPROP_REFPROP_ROOT` environment variable to make REFPROP integration easier
* Allow the configuration variables to be set via environment variables

Issues closed:

* `#1829 <https://github.com/CoolProp/CoolProp/issues/1829>`__ : CoolProp can't load REFPROP v10 mixtures on Debian 9
* `#1870 <https://github.com/CoolProp/CoolProp/issues/1870>`__ : n-pentane inconsistency properties
* `#2400 <https://github.com/CoolProp/CoolProp/issues/2400>`__ : CoolProp not able to compute subcooled liquid MM  properties
* `#2445 <https://github.com/CoolProp/CoolProp/issues/2445>`__ : Incorrect Enthalpy Value Using CoolProp-REFPROP Wrapper
* `#2447 <https://github.com/CoolProp/CoolProp/issues/2447>`__ : Incorrect Vapor Pressure Output for INCOMP::S800 (Syltherm 800)
* `#2472 <https://github.com/CoolProp/CoolProp/issues/2472>`__ : Workflow Python cibuildwheel failing on upload to TestPyPi
* `#2477 <https://github.com/CoolProp/CoolProp/issues/2477>`__ : How do I programme an isentropic compression to 140°C condensation temperature with Coolprop? (got a ValueError)
* `#2485 <https://github.com/CoolProp/CoolProp/issues/2485>`__ : 11 fluids in Brines and Solutions have exclusive range check on fraction_max where an inclusive check would be an improvement.
* `#2488 <https://github.com/CoolProp/CoolProp/issues/2488>`__ : Incompressible fitting code is no longer working
* `#2497 <https://github.com/CoolProp/CoolProp/issues/2497>`__ : Unicode error in State class with coolprop 6.7.0
* `#2501 <https://github.com/CoolProp/CoolProp/issues/2501>`__ : Add options for REFPROP PATH to be set by environment variables
* `#2517 <https://github.com/CoolProp/CoolProp/issues/2517>`__ : Document COOLPROP_REFPROP_ROOT
* `#2518 <https://github.com/CoolProp/CoolProp/issues/2518>`__ : Fix gitrevision when using pipx run build
* `#2519 <https://github.com/CoolProp/CoolProp/issues/2519>`__ : Allow all config variables to be overwritten by environment variables at first load
* `#2520 <https://github.com/CoolProp/CoolProp/issues/2520>`__ : Fix Octave building
* `#2531 <https://github.com/CoolProp/CoolProp/issues/2531>`__ : Test that __gitrevision__ is being properly populated

Pull requests merged:

* `#2478 <https://github.com/CoolProp/CoolProp/pull/2478>`__ : Bump fmtlib to 11.1.3
* `#2482 <https://github.com/CoolProp/CoolProp/pull/2482>`__ : Fix a bunch of bugs with D,U inputs in REFPROP backend
* `#2496 <https://github.com/CoolProp/CoolProp/pull/2496>`__ : Add set_cubic_alpha_C function to python wrapper
* `#2532 <https://github.com/CoolProp/CoolProp/pull/2532>`__ : Overwrite config with env


6.7.0
-----

Highlights:

* Added wheels for Python 3.13
* Added EOS for R-1336mzz(E)

Issues closed:

* `#2307 <https://github.com/CoolProp/CoolProp/issues/2307>`__ : Feature Request: Implementation of the novel Refrigerant R1336mzz(e) into HEOS Backend
* `#2325 <https://github.com/CoolProp/CoolProp/issues/2325>`__ : HEOS::R1336MZZE does not work properly
* `#2430 <https://github.com/CoolProp/CoolProp/issues/2430>`__ : Support for python 3.13
* `#2462 <https://github.com/CoolProp/CoolProp/issues/2462>`__ : Python3.13 getting same error as #1876 Python 3.8 : Error in import #1876

Pull requests merged:

* `#2309 <https://github.com/CoolProp/CoolProp/pull/2309>`__ : Addition of EoS JSON of R1336mzz(E) from Akasaka-IJT-2023
* `#2329 <https://github.com/CoolProp/CoolProp/pull/2329>`__ : Fix the triple points densities for R-1336mzz(E)
* `#2341 <https://github.com/CoolProp/CoolProp/pull/2341>`__ : Update build process for LibreOffice wrapper
* `#2342 <https://github.com/CoolProp/CoolProp/pull/2342>`__ : Include stdbool for C interface
* `#2347 <https://github.com/CoolProp/CoolProp/pull/2347>`__ : Update CMakeLists.txt
* `#2351 <https://github.com/CoolProp/CoolProp/pull/2351>`__ : Fix bug introduced by 443a2fd
* `#2362 <https://github.com/CoolProp/CoolProp/pull/2362>`__ : update Excel-wrapper for Mac docs
* `#2396 <https://github.com/CoolProp/CoolProp/pull/2396>`__ : Add link to `coolprop-mat` repo
* `#2402 <https://github.com/CoolProp/CoolProp/pull/2402>`__ : Use temperature dependent hard sphere diameter for ion term in ePC-SAFT
* `#2404 <https://github.com/CoolProp/CoolProp/pull/2404>`__ : Improve Robustness of IF97 Reverse (P,H) and (P,S) Evaluations Along Saturation Curve
* `#2415 <https://github.com/CoolProp/CoolProp/pull/2415>`__ : Update index.rst
* `#2416 <https://github.com/CoolProp/CoolProp/pull/2416>`__ : Bypass Mathcad builder on pushes and PRs
* `#2418 <https://github.com/CoolProp/CoolProp/pull/2418>`__ : Update the Release Workflow for upload/download-artifact@v4 [skip ci]
* `#2419 <https://github.com/CoolProp/CoolProp/pull/2419>`__ : Fix libreoffice_builder
* `#2436 <https://github.com/CoolProp/CoolProp/pull/2436>`__ : Python 3.13 and replace distutils with setuptools PEP 632 – Deprecate distutils
* `#2439 <https://github.com/CoolProp/CoolProp/pull/2439>`__ : Fix np.NaN for numpy >=2
* `#2446 <https://github.com/CoolProp/CoolProp/pull/2446>`__ : Fix Plots of log-p-h diagrams
* `#2450 <https://github.com/CoolProp/CoolProp/pull/2450>`__ : Update msgpack-c and selectively add boost
* `#2463 <https://github.com/CoolProp/CoolProp/pull/2463>`__ : Support plotting in C++
* `#2471 <https://github.com/CoolProp/CoolProp/pull/2471>`__ : Get Mathcad Workflow Running Again

6.6.0
-----

Highlights:

* Added wheels for Python 3.12
* Added new functions to the library interface
* Include new binaries in the release workflow (Mathcad, Javascript)
* Fixed the base temperature bug in the compressible backend

Issues closed:

* `#1944 <https://github.com/CoolProp/CoolProp/issues/1944>`__ : coolprop in MathCAD - current version problem
* `#2198 <https://github.com/CoolProp/CoolProp/issues/2198>`__ : Binary folders have a "v" in their name
* `#2260 <https://github.com/CoolProp/CoolProp/issues/2260>`__ : manual install files not showing up on soundforge
* `#2278 <https://github.com/CoolProp/CoolProp/issues/2278>`__ : Javascript Wrapper unable to compiled for version coolprop 6.5.0
* `#2284 <https://github.com/CoolProp/CoolProp/issues/2284>`__ : Getting fugacity from the shared library
* `#2295 <https://github.com/CoolProp/CoolProp/issues/2295>`__ : Calculating enthalpy and entropy at exactly the middle value between min and max temperature does not work
* `#2310 <https://github.com/CoolProp/CoolProp/issues/2310>`__ : Wheels for Python 3.12

Pull requests merged:

* `#2213 <https://github.com/CoolProp/CoolProp/pull/2213>`__ : Use lazy initialization and avoid static objects
* `#2275 <https://github.com/CoolProp/CoolProp/pull/2275>`__ : CoolProp::apply_simple_mixing_rule missing from SWIG Wrapper
* `#2279 <https://github.com/CoolProp/CoolProp/pull/2279>`__ : Add javascript to the release script
* `#2286 <https://github.com/CoolProp/CoolProp/pull/2286>`__ : Add fugacity functions needed for compatability with `CoolProp.jl` pkg
* `#2291 <https://github.com/CoolProp/CoolProp/pull/2291>`__ : Added second_partial_deriv and  first_two_phase_deriv
* `#2294 <https://github.com/CoolProp/CoolProp/pull/2294>`__ : Update Mathcad docs for pre-compiled and discontinuation of Legacy Mathcad [skip-ci]
* `#2296 <https://github.com/CoolProp/CoolProp/pull/2296>`__ : Mathcad Wrapper README Formatting
* `#2317 <https://github.com/CoolProp/CoolProp/pull/2317>`__ : New C Interface Functions
* `#2320 <https://github.com/CoolProp/CoolProp/pull/2320>`__ : Food properties as incompressible liquids + ice
* `#2322 <https://github.com/CoolProp/CoolProp/pull/2322>`__ : Actions for Mathcad
* `#2323 <https://github.com/CoolProp/CoolProp/pull/2323>`__ : Incompresible versions of CoolProp fluids
* `#2324 <https://github.com/CoolProp/CoolProp/pull/2324>`__ : Fix base temperature and composition problems for incompressible fluids

6.5.0
-----

Highlights:

* Mostly small bugfixes and dependency updates
* Added ability to add predefined mixtures at runtime
* Updated transport models for CO2
* Fixed a bug in the hexane models

Issues closed:

* `#2051 <https://github.com/CoolProp/CoolProp/issues/2051>`__ : Cyclopentane EOS needs to be updated
* `#2142 <https://github.com/CoolProp/CoolProp/issues/2142>`__ : R1233zd does not work in the saturation region close to the bubble point
* `#2200 <https://github.com/CoolProp/CoolProp/issues/2200>`__ : CoolProp pure Hexane bug
* `#2201 <https://github.com/CoolProp/CoolProp/issues/2201>`__ : N-heptane has repeated IdealGasHelmholtzCP0AlyLee
* `#2205 <https://github.com/CoolProp/CoolProp/issues/2205>`__ : Python silently crashes when calling trivial_keyed_output on binary mixtures without specified mole fractions
* `#2251 <https://github.com/CoolProp/CoolProp/issues/2251>`__ : Unable to compile with fmt 10.0.0
* `#2265 <https://github.com/CoolProp/CoolProp/issues/2265>`__ : Sharp non-differentiable changes in thermal conductivity of CO2 and other gases
* `#2277 <https://github.com/CoolProp/CoolProp/issues/2277>`__ : Update State class

Pull requests merged:

* `#2203 <https://github.com/CoolProp/CoolProp/pull/2203>`__ : Provide better feedback for bad DQ inputs
* `#2207 <https://github.com/CoolProp/CoolProp/pull/2207>`__ : Verify that mole fractions are set before using them
* `#2214 <https://github.com/CoolProp/CoolProp/pull/2214>`__ : Change links from Google group to GitHub discussions
* `#2223 <https://github.com/CoolProp/CoolProp/pull/2223>`__ : Topic 2142
* `#2225 <https://github.com/CoolProp/CoolProp/pull/2225>`__ : update cyclopentane.json
* `#2230 <https://github.com/CoolProp/CoolProp/pull/2230>`__ : Topic-2200: Correct typo in n-Hexane rhoV auxilliary
* `#2238 <https://github.com/CoolProp/CoolProp/pull/2238>`__ : Incomp liqna
* `#2241 <https://github.com/CoolProp/CoolProp/pull/2241>`__ : Update index.rst
* `#2252 <https://github.com/CoolProp/CoolProp/pull/2252>`__ : Update fmt submodule to 10.0.0
* `#2261 <https://github.com/CoolProp/CoolProp/pull/2261>`__ : Create CITATION.bib
* `#2267 <https://github.com/CoolProp/CoolProp/pull/2267>`__ : implemented TCX Huber-JPCRD-2016 for CO2
* `#2268 <https://github.com/CoolProp/CoolProp/pull/2268>`__ : implemented VISC LAESECKE-JPCRD-2017-CO2


6.4.3
-----

Highlights:

* The first automated release that updates the homepage and all binaries

Issues closed:

* `#2196 <https://github.com/CoolProp/CoolProp/issues/2196>`__ : Automatically publish release binaries
* `#2197 <https://github.com/CoolProp/CoolProp/issues/2197>`__ : Add sdist for Python


6.4.2
-----

Highlights:

* The first release after 2 years
* Fixed the values in the vicinity of the critical point of ammonia
* Added Python wheels for Python 3.6 through 3.11 on many different architectures
* Added a reverse T(p,h) function to IF97
* Exposed more functions in the CoolPropLib interface
* Fixed a faulty density calculation for ice
* Added PC-SAFT as indepedent backend

Deprecated:

* Dropped support for Python 2.x

Issues Closed:

* `#1867 <https://github.com/CoolProp/CoolProp/issues/1867>`__ : TypeError after importing CoolProp / pip installation on Raspberry Pi
* `#1884 <https://github.com/CoolProp/CoolProp/issues/1884>`__ : Typo in enthalpy's unit of measure
* `#1962 <https://github.com/CoolProp/CoolProp/issues/1962>`__ : Ammonia (and maybe other?) calculations fail at the critical point
* `#1963 <https://github.com/CoolProp/CoolProp/issues/1963>`__ : Some examples don't work in docs
* `#1974 <https://github.com/CoolProp/CoolProp/issues/1974>`__ : Fix reducing density for Nitrogen
* `#1980 <https://github.com/CoolProp/CoolProp/issues/1980>`__ : Wrong alias in "R1243zf.json"
* `#1981 <https://github.com/CoolProp/CoolProp/issues/1981>`__ : Python CoolProp package doesn't work on Python 3.9.0 (32 bit and 64 bit)
* `#1992 <https://github.com/CoolProp/CoolProp/issues/1992>`__ : Installation errors with Python 3.9
* `#1999 <https://github.com/CoolProp/CoolProp/issues/1999>`__ :  PropsSI failed ungracefully with Water::IF97
* `#2003 <https://github.com/CoolProp/CoolProp/issues/2003>`__ : build error on MacOS 11.2 Big Sur
* `#2010 <https://github.com/CoolProp/CoolProp/issues/2010>`__ : cannot build the object library (COOLPROP_OBJECT_LIBRARY)
* `#2017 <https://github.com/CoolProp/CoolProp/issues/2017>`__ : I'm not able to install the coolprop with pip in python ...
* `#2020 <https://github.com/CoolProp/CoolProp/issues/2020>`__ : PC-SAFT integration
* `#2025 <https://github.com/CoolProp/CoolProp/issues/2025>`__ : Error in HAPropsSI when using enthalpy as an input (Excel VBA)
* `#2033 <https://github.com/CoolProp/CoolProp/issues/2033>`__ : Compatibility with Silicon chip in MacOS Big Sur 11.5.1
* `#2043 <https://github.com/CoolProp/CoolProp/issues/2043>`__ : Cannot create propertyplot for ammonia
* `#2049 <https://github.com/CoolProp/CoolProp/issues/2049>`__ : PropsSI("PHASE") calculate with ammonia, get error "options.p is not valid in saturation_T_pure_1D_P"
* `#2052 <https://github.com/CoolProp/CoolProp/issues/2052>`__ : How to install Coolprop in MacOS which has M1 chip?
* `#2053 <https://github.com/CoolProp/CoolProp/issues/2053>`__ : Small rounding issues for water
* `#2054 <https://github.com/CoolProp/CoolProp/issues/2054>`__ : Rounding for reducing density for R236ea
* `#2055 <https://github.com/CoolProp/CoolProp/issues/2055>`__ : Rounding for reducing density for nitrogen
* `#2067 <https://github.com/CoolProp/CoolProp/issues/2067>`__ : Adding a new fluid and compiled it. Not working when function is used.
* `#2073 <https://github.com/CoolProp/CoolProp/issues/2073>`__ : PHI0 density derivatives with REFPROP backend are wrong
* `#2078 <https://github.com/CoolProp/CoolProp/issues/2078>`__ : Python 3.8: Error in import
* `#2081 <https://github.com/CoolProp/CoolProp/issues/2081>`__ : Add support to release linux aarch64 wheels
* `#2095 <https://github.com/CoolProp/CoolProp/issues/2095>`__ : Issue when compiling shared library in docker on M1 - unrecognized command-line option ‘-m64’
* `#2100 <https://github.com/CoolProp/CoolProp/issues/2100>`__ : Cubic Mixtures: ideal gas contribution doesn't work properly (Rcomponent is wrong))
* `#2113 <https://github.com/CoolProp/CoolProp/issues/2113>`__ : Installation failed when using command: pip install coolprop
* `#2114 <https://github.com/CoolProp/CoolProp/issues/2114>`__ : Trouble installing MATLAB wrapper via Python
* `#2119 <https://github.com/CoolProp/CoolProp/issues/2119>`__ : Python bindings: Call for help from the community
* `#2126 <https://github.com/CoolProp/CoolProp/issues/2126>`__ : CoolProp 6.4.2dev0, MATLAB wrapper with Python 3.9
* `#2149 <https://github.com/CoolProp/CoolProp/issues/2149>`__ : Bug in the departure function parameters for GeneralizedHFC in CoolProp
* `#2178 <https://github.com/CoolProp/CoolProp/issues/2178>`__ : Please update github release
* `#2184 <https://github.com/CoolProp/CoolProp/issues/2184>`__ : CoolProp Online throwing internal error
* `#2186 <https://github.com/CoolProp/CoolProp/issues/2186>`__ : Ammonia critical point issue behaviour
* `#2187 <https://github.com/CoolProp/CoolProp/issues/2187>`__ : The online version of CoolProp cannot work
* `#2190 <https://github.com/CoolProp/CoolProp/issues/2190>`__ : Humid air property function HAPropsSI is not reversible
* `#2192 <https://github.com/CoolProp/CoolProp/issues/2192>`__ : Update the changelog for v6.4.2

Pull requests merged:

* `#1977 <https://github.com/CoolProp/CoolProp/pull/1977>`__ : Add Rust Wrapper
* `#1990 <https://github.com/CoolProp/CoolProp/pull/1990>`__ : Fix cxx17
* `#1993 <https://github.com/CoolProp/CoolProp/pull/1993>`__ : LibreOffice: Use pip for installing CoolProp python package
* `#2005 <https://github.com/CoolProp/CoolProp/pull/2005>`__ : Fix cxx17
* `#2008 <https://github.com/CoolProp/CoolProp/pull/2008>`__ : Fix build on macOS
* `#2011 <https://github.com/CoolProp/CoolProp/pull/2011>`__ : A minor correction in case of COOLPROP_OBJECT_LIBRARY=ON
* `#2050 <https://github.com/CoolProp/CoolProp/pull/2050>`__ : Update index.rst for the C# Wrapper
* `#2056 <https://github.com/CoolProp/CoolProp/pull/2056>`__ : Fix typo in iQ description
* `#2058 <https://github.com/CoolProp/CoolProp/pull/2058>`__ : IF97 Backend Q and Phase Patch
* `#2062 <https://github.com/CoolProp/CoolProp/pull/2062>`__ : Updated info for the C# Wrapper
* `#2076 <https://github.com/CoolProp/CoolProp/pull/2076>`__ : Included CoolPropJavascriptDemo
* `#2084 <https://github.com/CoolProp/CoolProp/pull/2084>`__ : Add functions to CoolPropLib
* `#2097 <https://github.com/CoolProp/CoolProp/pull/2097>`__ : Add github action to build python wheels (including python 3.9 and 3.10)
* `#2098 <https://github.com/CoolProp/CoolProp/pull/2098>`__ : Github Actions: add shared library and doxygen workflows.
* `#2101 <https://github.com/CoolProp/CoolProp/pull/2101>`__ : Fix Rcomponent in calc_alpha0_deriv_nocache
* `#2103 <https://github.com/CoolProp/CoolProp/pull/2103>`__ : Lint: use automated tooling to reformat C++ and CMakeLists files
* `#2105 <https://github.com/CoolProp/CoolProp/pull/2105>`__ : Bump Catch  1 to Catch v3.0.0-preview4
* `#2106 <https://github.com/CoolProp/CoolProp/pull/2106>`__ : Cppcheck workflow
* `#2107 <https://github.com/CoolProp/CoolProp/pull/2107>`__ : Add bound-check to setter and getter functions
* `#2108 <https://github.com/CoolProp/CoolProp/pull/2108>`__ : Format macros + strip trailing whitespaces
* `#2109 <https://github.com/CoolProp/CoolProp/pull/2109>`__ : Configure upload to pypi/testpypi
* `#2110 <https://github.com/CoolProp/CoolProp/pull/2110>`__ : Fix mac cibuildwheel
* `#2116 <https://github.com/CoolProp/CoolProp/pull/2116>`__ : Fix mac sed
* `#2118 <https://github.com/CoolProp/CoolProp/pull/2118>`__ : Python bindings upload to (test)pypi fixes
* `#2120 <https://github.com/CoolProp/CoolProp/pull/2120>`__ : Missing a py37 build for Windows x64 + fix py38 win32 and py39 win32
* `#2122 <https://github.com/CoolProp/CoolProp/pull/2122>`__ : Simplify CoolProp python bindings cibuildwheel
* `#2132 <https://github.com/CoolProp/CoolProp/pull/2132>`__ : Bump IF97 to included reverse T(P,H) patch [skip ci]
* `#2133 <https://github.com/CoolProp/CoolProp/pull/2133>`__ : New functions for CoolPropLib
* `#2134 <https://github.com/CoolProp/CoolProp/pull/2134>`__ : Add fluid_param_string and get_JSONstring to cubic backend
* `#2135 <https://github.com/CoolProp/CoolProp/pull/2135>`__ : AbstractState functions for CoolPropLib
* `#2143 <https://github.com/CoolProp/CoolProp/pull/2143>`__ : Corrected rho_ice route by replacing g_ice with dg_dp_Ice in Ice.cpp
* `#2146 <https://github.com/CoolProp/CoolProp/pull/2146>`__ : Bump FindMathematica to most recent version
* `#2161 <https://github.com/CoolProp/CoolProp/pull/2161>`__ : improve PC-SAFT flash
* `#2164 <https://github.com/CoolProp/CoolProp/pull/2164>`__ : Updated info about SharpProp (3-party wrapper for C#)
* `#2165 <https://github.com/CoolProp/CoolProp/pull/2165>`__ : Added info about PyFluids (3-party wrapper for Python)
* `#2173 <https://github.com/CoolProp/CoolProp/pull/2173>`__ : Prevent crashes near critical density due to saturation calc
* `#2176 <https://github.com/CoolProp/CoolProp/pull/2176>`__ : add PCSAFT page in docs
* `#2191 <https://github.com/CoolProp/CoolProp/pull/2191>`__ : Build the docs for v6.4.2


6.4.1
-----

Highlights:

* Fixed the nightly builds
* Added documentation for the NuGet packages by MadsKirkFoged

Deprecated:

* Removed the n-dimensional input for Python due to too many bugs

Issues Closed:

* `#1960 <https://github.com/CoolProp/CoolProp/issues/1960>`__ : Docs do not build
* `#1952 <https://github.com/CoolProp/CoolProp/issues/1952>`__ : CoolProp Module not Found
* `#1942 <https://github.com/CoolProp/CoolProp/issues/1942>`__ : Help with DLL hell
* `#1940 <https://github.com/CoolProp/CoolProp/issues/1940>`__ : CoolProp import doesn't work in v6.4.0

Pull Requests merged:

* `#1957 <https://github.com/CoolProp/CoolProp/pull/1957>`__ : Update BaseObjects.py
* `#1949 <https://github.com/CoolProp/CoolProp/pull/1949>`__ : fixed typo with units for sigma
* `#1947 <https://github.com/CoolProp/CoolProp/pull/1947>`__ : Update index.rst
* `#1932 <https://github.com/CoolProp/CoolProp/pull/1932>`__ : Allow nD-array input to PropsSI


6.4.0
-----

Highlights:

* Added a working version of PC-SAFT EOS (big thanks to Zach Baird)
* Updated EOS for neon, helium
* Added Python 3.8 wheels

Deprecated:

* Python 2.7 interface. This will be the last release supporting Python 2.7
* 32-bit builds on OSX

Issues Closed:

* `#1922 <https://github.com/CoolProp/CoolProp/issues/1922>`__ : Bug: The density of air is off by a magnitude of 10 given the P and T inputs specified below
* `#1915 <https://github.com/CoolProp/CoolProp/issues/1915>`__ : Error in Low Level Interface example code on coolprop.org
* `#1857 <https://github.com/CoolProp/CoolProp/issues/1857>`__ : calc_name is not implemented for REFPROP backend
* `#1856 <https://github.com/CoolProp/CoolProp/issues/1856>`__ : List of incompressible fluids/mixtures is missing
* `#1855 <https://github.com/CoolProp/CoolProp/issues/1855>`__ : Python AbstractState has no attribute 'compressibility_factor'
* `#1848 <https://github.com/CoolProp/CoolProp/issues/1848>`__ : PR density calc fail

Pull Requests merged:

* `#1921 <https://github.com/CoolProp/CoolProp/pull/1921>`__ : fix typos in pcsaft json
* `#1916 <https://github.com/CoolProp/CoolProp/pull/1916>`__ : Fix second_partial_deriv example
* `#1913 <https://github.com/CoolProp/CoolProp/pull/1913>`__ : Fix pcsaft flash
* `#1906 <https://github.com/CoolProp/CoolProp/pull/1906>`__ : Update index.rst
* `#1903 <https://github.com/CoolProp/CoolProp/pull/1903>`__ : Update index.rst adding PropiedadesDeFluidos Tool
* `#1901 <https://github.com/CoolProp/CoolProp/pull/1901>`__ : for CDNJS auto-update request
* `#1896 <https://github.com/CoolProp/CoolProp/pull/1896>`__ : Update init.py byte string in split for Py3.8
* `#1891 <https://github.com/CoolProp/CoolProp/pull/1891>`__ : Fix uppercase-only fluid naming
* `#1885 <https://github.com/CoolProp/CoolProp/pull/1885>`__ : fixed typo in getos() and else statement
* `#1881 <https://github.com/CoolProp/CoolProp/pull/1881>`__ : Fixed crash in PTflash_twophase::build_arrays
* `#1878 <https://github.com/CoolProp/CoolProp/pull/1878>`__ : Py38
* `#1877 <https://github.com/CoolProp/CoolProp/pull/1877>`__ : Adding PC-SAFT EOS
* `#1875 <https://github.com/CoolProp/CoolProp/pull/1875>`__ : Document apply_simple_mixing_rule initialisation behaviour
* `#1842 <https://github.com/CoolProp/CoolProp/pull/1842>`__ : fixes in doxygen docu for fundamental derivative
* `#1838 <https://github.com/CoolProp/CoolProp/pull/1838>`__ : Allow list delimiter to be changed
* `#1837 <https://github.com/CoolProp/CoolProp/pull/1837>`__ : Never allow two-phase SOS. 


6.3.0
-----

Highlights:

* The molar mass gets now reset properly - affected mixture calculations with changing concentrations.
* The humid air calculations check the inputs and outputs according to the limits from the publication.
* The isentropic expansion coefficient can now be accessed directly.
* ... and a lot of little bugfixes (see issues)

Issues Closed:

* `#1820 <https://github.com/CoolProp/CoolProp/issues/1820>`__ : Humid air example fails due to new limits
* `#1815 <https://github.com/CoolProp/CoolProp/issues/1815>`__ : molar_mass not getting cleared
* `#1811 <https://github.com/CoolProp/CoolProp/issues/1811>`__ : Humid air properties above 388 K
* `#1786 <https://github.com/CoolProp/CoolProp/issues/1786>`__ : Incompressible docs not building properly
* `#1784 <https://github.com/CoolProp/CoolProp/issues/1784>`__ : Sphinx builder still broken
* `#1782 <https://github.com/CoolProp/CoolProp/issues/1782>`__ : OSX 10.14 builds
* `#1778 <https://github.com/CoolProp/CoolProp/issues/1778>`__ : There are no nightly builds after 2018/11/04
* `#1777 <https://github.com/CoolProp/CoolProp/issues/1777>`__ : Building from the PyPI sdist on Python 3.7 results in compilation errors on macOS
* `#1775 <https://github.com/CoolProp/CoolProp/issues/1775>`__ : Tmin function cannot be evaluated at 0.0 concentration for incomp fluids
* `#1763 <https://github.com/CoolProp/CoolProp/issues/1763>`__ : Mathcad 15 binary builds dropped as of version 6.2
* `#1762 <https://github.com/CoolProp/CoolProp/issues/1762>`__ : IF97 Documentation Page Error
* `#1760 <https://github.com/CoolProp/CoolProp/issues/1760>`__ : Android Wrapper error at 6.2.0 and 6.2.2dev
* `#1759 <https://github.com/CoolProp/CoolProp/issues/1759>`__ : Memory leak in Mathematica interface
* `#1758 <https://github.com/CoolProp/CoolProp/issues/1758>`__ : Build AbstractState object from stored tabular data
* `#1756 <https://github.com/CoolProp/CoolProp/issues/1756>`__ : Issue with incompressible fluid in v6.2.1
* ``#1753`` : numpy.core.multiarray failed to import (Issue disappeared from history)
* `#1752 <https://github.com/CoolProp/CoolProp/issues/1752>`__ : Add fluids to CoolProp if you are using matlab
* `#1748 <https://github.com/CoolProp/CoolProp/issues/1748>`__ : Apostrophe should be escaped in '...' strings or be used in "..." string
* `#1745 <https://github.com/CoolProp/CoolProp/issues/1745>`__ : Surface Tension calculation failing ungracefully
* `#1744 <https://github.com/CoolProp/CoolProp/issues/1744>`__ : Error value Excel on Mac
* `#1742 <https://github.com/CoolProp/CoolProp/issues/1742>`__ : r404a JT valve error
* `#1741 <https://github.com/CoolProp/CoolProp/issues/1741>`__ : Wrapper for OCTAVE-4.x.x 32 bit for Windows
* `#1734 <https://github.com/CoolProp/CoolProp/issues/1734>`__ : Can I access the older 'Props' functions in CoolProp 6
* `#1732 <https://github.com/CoolProp/CoolProp/issues/1732>`__ : Error 53 Excel Wrapper MacBook Issue
* `#1731 <https://github.com/CoolProp/CoolProp/issues/1731>`__ : Will CoolProp contain R513a refrigerant properties in the near future??
* `#1724 <https://github.com/CoolProp/CoolProp/issues/1724>`__ : REFPROP v10.0 enthalpy/pressure look-up bug
* `#1717 <https://github.com/CoolProp/CoolProp/issues/1717>`__ : Coolprop cannot work on local JS
* `#1708 <https://github.com/CoolProp/CoolProp/issues/1708>`__ : calc_phase missing for REFPROP backend.
* `#1707 <https://github.com/CoolProp/CoolProp/issues/1707>`__ : Inconsistency in incompressible backend when getting fluid name()
* `#1700 <https://github.com/CoolProp/CoolProp/issues/1700>`__ : HAPropsSi broken in 6.1.1dev for R(p,T,h)
* `#1618 <https://github.com/CoolProp/CoolProp/issues/1618>`__ : Excel and Python wrapper, HAPropsSI problem with P_w input
* `#1601 <https://github.com/CoolProp/CoolProp/issues/1601>`__ : ValueError: HAProps failed ungracefully with inputs: "W","T",2.7852603934336025e+02,"P",1.0132500000000000e+05,"H",1.4114309647910737e+04
* `#1465 <https://github.com/CoolProp/CoolProp/issues/1465>`__ : Humid air calculations when dry bulb is above freezing but wet bulb is below freezing

Pull Requests merged:

* `#1823 <https://github.com/CoolProp/CoolProp/pull/1823>`__ : Robustify humid air limit checks
* `#1814 <https://github.com/CoolProp/CoolProp/pull/1814>`__ : Feature/docs py3
* `#1813 <https://github.com/CoolProp/CoolProp/pull/1813>`__ : Added limits to the humid air properties, closes #1811
* `#1810 <https://github.com/CoolProp/CoolProp/pull/1810>`__ : Use std::shared_ptr if available in VS
* `#1797 <https://github.com/CoolProp/CoolProp/pull/1797>`__ : Set _phase in REFPROP backend and return it in calc_phase()
* `#1791 <https://github.com/CoolProp/CoolProp/pull/1791>`__ : Add isentropic expansion coefficient
* `#1787 <https://github.com/CoolProp/CoolProp/pull/1787>`__ : Add conda install instructions from conda-forge
* `#1783 <https://github.com/CoolProp/CoolProp/pull/1783>`__ : Feature/recent compilers
* `#1773 <https://github.com/CoolProp/CoolProp/pull/1773>`__ : Make wrapper for LibreOffice an extension
* `#1770 <https://github.com/CoolProp/CoolProp/pull/1770>`__ : Disambiguate IF97 Fluid Names - Water only
* `#1767 <https://github.com/CoolProp/CoolProp/pull/1767>`__ : Add IF97 links to CoolProp homepage and backends page
* `#1765 <https://github.com/CoolProp/CoolProp/pull/1765>`__ : Patch PropsSI for INCOMP fluid with zero mass fraction
* `#1761 <https://github.com/CoolProp/CoolProp/pull/1761>`__ : Free input strings in Mathematica interface
* `#1755 <https://github.com/CoolProp/CoolProp/pull/1755>`__ : Throw sensible error message if single-phase surface tension requested
* `#1751 <https://github.com/CoolProp/CoolProp/pull/1751>`__ : update syntax to julia 1.0

6.2.1
-----

Only a minor fix to the Javascript wrapper


6.2.0
-----

New Features:

* Added a new EoS for heavy water
* Added pre-built wheels for Python 3.6 and Python 3.7
* The MATLAB wrappers have been abandoned in favour of Python-based calls
* Add phase specification to high-level interface
* LabVIEW VIs can now call PropsSI and Props1SI
* Added a wrapper for Android
* ... and a lot of little bugfixes (see issues)

Issues Closed:

* `#1699 <https://github.com/CoolProp/CoolProp/issues/1699>`__ : Pip Install problem with Ubuntu 18.04 and Python 3.6.3
* `#1682 <https://github.com/CoolProp/CoolProp/issues/1682>`__ : Coolprop.Coolprop module does not exist
* `#1672 <https://github.com/CoolProp/CoolProp/issues/1672>`__ : In ODEintegrator, limits are wrong for backwards
* `#1662 <https://github.com/CoolProp/CoolProp/issues/1662>`__ : Wrong results when using INCOMP (incompressible) fluids using high-level interface after importing matplotlib.pyplot
* `#1661 <https://github.com/CoolProp/CoolProp/issues/1661>`__ : install fail with python 3.6 in anaconda for win10
* `#1659 <https://github.com/CoolProp/CoolProp/issues/1659>`__ : More reducing state resetting needed when fractions set
* `#1654 <https://github.com/CoolProp/CoolProp/issues/1654>`__ : Version 6.1 with Python 3.6.1 Anaconda (64-bit)
* `#1652 <https://github.com/CoolProp/CoolProp/issues/1652>`__ : Problem with saturated vapor internal energy calculations with quality/density inputs
* `#1649 <https://github.com/CoolProp/CoolProp/issues/1649>`__ : Cannot cimport CoolProp into cython in python 3.6
* `#1647 <https://github.com/CoolProp/CoolProp/issues/1647>`__ : Parsing of Mixtures depends on LOCALE
* `#1630 <https://github.com/CoolProp/CoolProp/issues/1630>`__ : Predefined mixture cannot have uppercase .MIX
* `#1629 <https://github.com/CoolProp/CoolProp/issues/1629>`__ : Phase envelopes fail for predefined mixtures with REFPROP backend
* `#1607 <https://github.com/CoolProp/CoolProp/issues/1607>`__ : Tabular Backend Fails with HmassP_INPUTS when iphase_twophase Imposed
* `#1604 <https://github.com/CoolProp/CoolProp/issues/1604>`__ : v6.2?
* `#1603 <https://github.com/CoolProp/CoolProp/issues/1603>`__ : Parse out Zero Mass Fraction Components in High-Level Interface
* `#1602 <https://github.com/CoolProp/CoolProp/issues/1602>`__ : hmass() gives strange result after calling update() with PQ_INPUTS in specific case
* `#1582 <https://github.com/CoolProp/CoolProp/issues/1582>`__ : Buildbot update
* `#1563 <https://github.com/CoolProp/CoolProp/issues/1563>`__ : Unify AbstractState's behavior when using HEOS or the tabular interpolations schemes
* `#1551 <https://github.com/CoolProp/CoolProp/issues/1551>`__ : Import of matplotlib.pyplot results in error for mixtures
* `#1530 <https://github.com/CoolProp/CoolProp/issues/1530>`__ : Catch tests failing
* `#1455 <https://github.com/CoolProp/CoolProp/issues/1455>`__ : apply_simple_mixing_rule broken
* `#1439 <https://github.com/CoolProp/CoolProp/issues/1439>`__ : Wrong dam_dtau for Twu
* `#1426 <https://github.com/CoolProp/CoolProp/issues/1426>`__ : UNIFAQ compile errors
* `#1422 <https://github.com/CoolProp/CoolProp/issues/1422>`__ : Ttriple wrong for REFPROP for water
* `#1406 <https://github.com/CoolProp/CoolProp/issues/1406>`__ : StateContainer print fails
* `#1396 <https://github.com/CoolProp/CoolProp/issues/1396>`__ : Formulas are wrong for dichloroethane and ethylene oxide
* `#1393 <https://github.com/CoolProp/CoolProp/issues/1393>`__ : Crash when set_mole_fractions() not called
* `#1381 <https://github.com/CoolProp/CoolProp/issues/1381>`__ : Calling acentric factor with cubic equation
* `#1372 <https://github.com/CoolProp/CoolProp/issues/1372>`__ : inconsistent result with mixture of "Ethylbenzene[0.5]&P-XYLENE[0.5]"<>"ethylbenzene[0.5]&P-XYLENE[0.5]"
* `#1371 <https://github.com/CoolProp/CoolProp/pull/1371>`__ : Get JSON string for fluid at runtime
* `#1369 <https://github.com/CoolProp/CoolProp/pull/1369>`__ : Return 'n/a'  REFPROP version when not loaded or supported.
* `#1368 <https://github.com/CoolProp/CoolProp/issues/1368>`__ : segmentation fault when calling get_global_param_string("REFPROP_version") from Python
* `#1366 <https://github.com/CoolProp/CoolProp/pull/1366>`__ : Allow fluids to be provided (and overwritten) at runtime; closes #1345
* `#1365 <https://github.com/CoolProp/CoolProp/pull/1365>`__ : SMath Wrapper refactoring
* `#1362 <https://github.com/CoolProp/CoolProp/issues/1362>`__ : LabVIEW VIs to call PropsSI and Props1SI
* `#1361 <https://github.com/CoolProp/CoolProp/issues/1361>`__ : Re-enable alpha0 mixture derivative tests for cubics
* `#1359 <https://github.com/CoolProp/CoolProp/pull/1359>`__ : Allow for cubic transformations in HEOS multi-fluid model
* `#1355 <https://github.com/CoolProp/CoolProp/issues/1355>`__ : SMath Wrapper refactoring
* `#1354 <https://github.com/CoolProp/CoolProp/issues/1354>`__ : splined properties, _fluid_type and _phase not cleared in AbstractState.h
* `#1352 <https://github.com/CoolProp/CoolProp/issues/1352>`__ : Faulty state update with DmassT_inputs in HEOS backend with specified phase
* `#1350 <https://github.com/CoolProp/CoolProp/issues/1350>`__ : Simulation error when using ExternalMedia in Dymola
* `#1348 <https://github.com/CoolProp/CoolProp/issues/1348>`__ : Allow alpha0 to be provided for cubic EOS
* `#1347 <https://github.com/CoolProp/CoolProp/pull/1347>`__ : Add ability to ignore setup errors for REFPROP mixtures
* `#1343 <https://github.com/CoolProp/CoolProp/issues/1343>`__ : Call git in the dev folder
* `#1339 <https://github.com/CoolProp/CoolProp/pull/1339>`__ : Set a standard departure function through the AbstractState
* `#1333 <https://github.com/CoolProp/CoolProp/issues/1333>`__ : Make it possible to use x[i]=0 in some alpha0 derivatives
* `#1329 <https://github.com/CoolProp/CoolProp/issues/1329>`__ : DO NOT allow for over-writing of departure functions when loading defaults
* `#1328 <https://github.com/CoolProp/CoolProp/issues/1328>`__ : Dmass wrong for saturated states for REFPROP
* `#1325 <https://github.com/CoolProp/CoolProp/issues/1325>`__ : Also export HAProps_Aux to pybind11 interface
* `#1324 <https://github.com/CoolProp/CoolProp/issues/1324>`__ : Figure out problem with linux wheels
* `#1323 <https://github.com/CoolProp/CoolProp/pull/1323>`__ : Added PQ and QT Input Pairs to provide Saturation Values to IF97 Backend
* `#1322 <https://github.com/CoolProp/CoolProp/pull/1322>`__ : Bigger buffer size for Julia wrapper
* `#1321 <https://github.com/CoolProp/CoolProp/issues/1321>`__ : Finally fix phase envelopes again
* `#1320 <https://github.com/CoolProp/CoolProp/issues/1320>`__ : Figure out why catch runs take forever on "*"nix
* `#1319 <https://github.com/CoolProp/CoolProp/issues/1319>`__ : Fix python windows builds
* `#1318 <https://github.com/CoolProp/CoolProp/issues/1318>`__ : Move entire Emscripten interface into its own file that is included separately
* `#1317 <https://github.com/CoolProp/CoolProp/issues/1317>`__ : Loading HMX.BNC through the DLL yields weird behavior
* `#1316 <https://github.com/CoolProp/CoolProp/pull/1316>`__ : Added configuration options for MSVCRT linking, changed the output di…
* `#1314 <https://github.com/CoolProp/CoolProp/issues/1314>`__ : Android Wrapper
* `#1312 <https://github.com/CoolProp/CoolProp/pull/1312>`__ : First step toward #1310
* `#1309 <https://github.com/CoolProp/CoolProp/issues/1309>`__ : version 6.1.0 not available from pypi
* `#1308 <https://github.com/CoolProp/CoolProp/pull/1308>`__ : Add Trivial Parameter calls to IF97 Backend
* `#1307 <https://github.com/CoolProp/CoolProp/issues/1307>`__ : get_config_string returns nothing in python
* `#1306 <https://github.com/CoolProp/CoolProp/issues/1306>`__ : Typo in CO2+Argon coefficients
* `#1305 <https://github.com/CoolProp/CoolProp/issues/1305>`__ : Fix some warnings in MSVC 2015
* `#1304 <https://github.com/CoolProp/CoolProp/pull/1304>`__ : Parse refprop HMX.BNC file and load coefficients
* `#1303 <https://github.com/CoolProp/CoolProp/issues/1303>`__ : call refprop from coolprop in scilab on linux
* `#1302 <https://github.com/CoolProp/CoolProp/pull/1302>`__ : Export cubic's alpha functions
* `#1300 <https://github.com/CoolProp/CoolProp/issues/1300>`__ : Add criticality_contour_values to pybind11 interface
* `#1299 <https://github.com/CoolProp/CoolProp/issues/1299>`__ : Add config keys to pybind11 interface
* `#1298 <https://github.com/CoolProp/CoolProp/issues/1298>`__ : HAPropsSI H, p, W lookups not working past 5.0.0
* `#1296 <https://github.com/CoolProp/CoolProp/issues/1296>`__ : Add phases enum to pybind11 interface
* `#1295 <https://github.com/CoolProp/CoolProp/issues/1295>`__ : Specify the minimum delta for spinodal tracer as config variable
* `#1294 <https://github.com/CoolProp/CoolProp/issues/1294>`__ : Add parser for HMX.BNC from REFPROP
* `#1292 <https://github.com/CoolProp/CoolProp/issues/1292>`__ : Source zip file on SourceForge is not correct again...
* `#1289 <https://github.com/CoolProp/CoolProp/issues/1289>`__ : Make triple point accessible in HEOS::get_fluid_constant
* `#1285 <https://github.com/CoolProp/CoolProp/issues/1285>`__ : Allow fluids to be overwritten
* `#1279 <https://github.com/CoolProp/CoolProp/issues/1279>`__ : Add phase specification to high-level interface
* `#1253 <https://github.com/CoolProp/CoolProp/issues/1253>`__ : Implement derivatives of alpha0 w.r.t. tau, delta
* `#1249 <https://github.com/CoolProp/CoolProp/issues/1249>`__ : IF97 Error in CoolProp Wrapping for SMath
* `#969 <https://github.com/CoolProp/CoolProp/issues/969>`__ : Support mixtures with component mole fractions of zero

Pull Requests merged:

* `#1675 <https://github.com/CoolProp/CoolProp/pull/1675>`__ : Let DARWIN build with libc++
* `#1666 <https://github.com/CoolProp/CoolProp/pull/1666>`__ : Make string->float conversion aware of the locale
* `#1665 <https://github.com/CoolProp/CoolProp/pull/1665>`__ : Patches PropsSI imposed phase for backends other than HEOS
* `#1660 <https://github.com/CoolProp/CoolProp/pull/1660>`__ : Update PropsSI() to Parse Imposed Phase Strings on Input Keys
* `#1656 <https://github.com/CoolProp/CoolProp/pull/1656>`__ : Mistake in function 'inline_label' in CoolProp/Plots/Common.py
* `#1645 <https://github.com/CoolProp/CoolProp/pull/1645>`__ : Provide return string from PhaseSI() if phase can't be determined.
* `#1609 <https://github.com/CoolProp/CoolProp/pull/1609>`__ : editorconfig
* `#1606 <https://github.com/CoolProp/CoolProp/pull/1606>`__ : Patch PT_flash() to update _phase with imposed phase, in case it changed
* `#1464 <https://github.com/CoolProp/CoolProp/pull/1464>`__ : Fix a few REFPROP functions; closes #1422
* `#1460 <https://github.com/CoolProp/CoolProp/pull/1460>`__ : Greatly improve the stability of REFPROP mixture calls at saturation …
* `#1459 <https://github.com/CoolProp/CoolProp/pull/1459>`__ : Call SATTP properly when QT inputs are given for REFPROP
* `#1458 <https://github.com/CoolProp/CoolProp/pull/1458>`__ : Actually set the Twu parameters if provided
* `#1457 <https://github.com/CoolProp/CoolProp/pull/1457>`__ : Add ierr checks to calls to SETKTV
* `#1450 <https://github.com/CoolProp/CoolProp/pull/1450>`__ : Fix typo in CoolPropLib.h
* `#1449 <https://github.com/CoolProp/CoolProp/pull/1449>`__ : Move F2K into emscripten_interface.cxx
* `#1448 <https://github.com/CoolProp/CoolProp/pull/1448>`__ : Update the ODE integrator to allow it to integrate backwards
* `#1376 <https://github.com/CoolProp/CoolProp/pull/1376>`__ : Update HumidAirProp.cpp

6.1.0
-----

New features:

* Windows installer for Microsoft Excel
* Added VTPR backend
* Twu and Mathias-Copeman attractive parameters can be set for PR and SRK
* Major improvements to Excel wrapper
* Added EOS for MDM of M. Thol
* Implemented first version of PT flash calculations for two-phase states
* Implemented PT flash for mixtures (not finished)
* Added a pybind11 module for CoolProp
* ... and a lot of little bugfixes (see issues)

Contributors to this release:
ibell, JonWel, jowr, babaksamareh, mikekaganski

* `#1290 <https://github.com/CoolProp/CoolProp/issues/1290>`__ : Catch runs should be Release builds
* `#1288 <https://github.com/CoolProp/CoolProp/issues/1288>`__ : Actually check if T < Tmelt for p > pmin
* `#1287 <https://github.com/CoolProp/CoolProp/issues/1287>`__ : Actually commit new pybind11 submodule
* `#1286 <https://github.com/CoolProp/CoolProp/issues/1286>`__ : in phase envelope construction, potential crash
* `#1284 <https://github.com/CoolProp/CoolProp/issues/1284>`__ : Make low-level interface accessible through high-level interface in FORTRAN
* `#1283 <https://github.com/CoolProp/CoolProp/pull/1283>`__ : Add pure fluid check to VTPR
* `#1282 <https://github.com/CoolProp/CoolProp/pull/1282>`__ : Correct typo, see #1270
* `#1281 <https://github.com/CoolProp/CoolProp/issues/1281>`__ : Add ability to add HEOS fluids as JSON at runtime
* `#1272 <https://github.com/CoolProp/CoolProp/pull/1272>`__ : Solves a bug in VTPR
* `#1271 <https://github.com/CoolProp/CoolProp/pull/1271>`__ : Remove possible division by 0, closes #1270
* `#1269 <https://github.com/CoolProp/CoolProp/pull/1269>`__ : SatL and SatV of type VTPR too
* `#1268 <https://github.com/CoolProp/CoolProp/issues/1268>`__ : Implement fluid_names for cubic backend
* `#1267 <https://github.com/CoolProp/CoolProp/issues/1267>`__ : PengRobinson doesn't pass alpha to SatL and SatV
* `#1266 <https://github.com/CoolProp/CoolProp/issues/1266>`__ : Small fixes for VTPR
* `#1264 <https://github.com/CoolProp/CoolProp/issues/1264>`__ : Update initialization for VTPR
* `#1262 <https://github.com/CoolProp/CoolProp/pull/1262>`__ : Set alpha function in JSON
* `#1261 <https://github.com/CoolProp/CoolProp/pull/1261>`__ : Update CMakeLists.txt
* `#1259 <https://github.com/CoolProp/CoolProp/issues/1259>`__ : Methanol-water mixture: strange results
* `#1258 <https://github.com/CoolProp/CoolProp/pull/1258>`__ : Solves a bug with cubic and mixtures
* `#1257 <https://github.com/CoolProp/CoolProp/pull/1257>`__ : Update iPhone compilation docs
* `#1255 <https://github.com/CoolProp/CoolProp/issues/1255>`__ : Allow ability to set Twu parameters for cubic EOS (from JSON)
* `#1252 <https://github.com/CoolProp/CoolProp/issues/1252>`__ : Implement set_double_array2D
* `#1250 <https://github.com/CoolProp/CoolProp/issues/1250>`__ : Implement coefficient derivatives of dYr_dxi in reducing function
* `#1248 <https://github.com/CoolProp/CoolProp/issues/1248>`__ : Problem with OSX compilation
* `#1240 <https://github.com/CoolProp/CoolProp/issues/1240>`__ : Make psi_plus public
* `#1239 <https://github.com/CoolProp/CoolProp/pull/1239>`__ : Shortcut VTPR when pure fluids, solves #1232
* `#1237 <https://github.com/CoolProp/CoolProp/issues/1237>`__ : Create an installer for selected Windows wrappers
* `#1235 <https://github.com/CoolProp/CoolProp/issues/1235>`__ : Excel 2016 Add-In Updates
* `#1234 <https://github.com/CoolProp/CoolProp/pull/1234>`__ : Add the ability to set limits in Consistency plots
* `#1232 <https://github.com/CoolProp/CoolProp/issues/1232>`__ : VTPR components with one group
* `#1230 <https://github.com/CoolProp/CoolProp/issues/1230>`__ : Allow ability to call REFPROP on OSX
* `#1229 <https://github.com/CoolProp/CoolProp/issues/1229>`__ : ConsistencyPlots updates
* `#1227 <https://github.com/CoolProp/CoolProp/issues/1227>`__ : Make all functions in DepartureFunction overrridable
* `#1226 <https://github.com/CoolProp/CoolProp/issues/1226>`__ : More critical point questions
* `#1222 <https://github.com/CoolProp/CoolProp/issues/1222>`__ : Critical point calc failure
* `#1221 <https://github.com/CoolProp/CoolProp/issues/1221>`__ : Take more steps in stability evaluator (at least 100)
* `#1220 <https://github.com/CoolProp/CoolProp/issues/1220>`__ : Add adaptive integrator code
* `#1219 <https://github.com/CoolProp/CoolProp/issues/1219>`__ : Double post_update in update_TP_guessrho
* `#1217 <https://github.com/CoolProp/CoolProp/issues/1217>`__ : Peng-Robinson issue with Hydrogen
* `#1215 <https://github.com/CoolProp/CoolProp/issues/1215>`__ : Vapour QT_INPUT with VTPR
* `#1214 <https://github.com/CoolProp/CoolProp/pull/1214>`__ : Refactor exceptions in CoolPropLib.cpp close #1200
* `#1213 <https://github.com/CoolProp/CoolProp/issues/1213>`__ : Add tests for Poling example with UNIFAC code
* `#1212 <https://github.com/CoolProp/CoolProp/issues/1212>`__ : Add derivatives of a*rho with respect to tau,delta,x
* `#1211 <https://github.com/CoolProp/CoolProp/pull/1211>`__ : Use aii_term and b0_ii from cubic
* `#1209 <https://github.com/CoolProp/CoolProp/pull/1209>`__ : Correct tau derivatives in VTPR
* `#1208 <https://github.com/CoolProp/CoolProp/pull/1208>`__ : Correct derivatives of am and test for VTPR
* `#1206 <https://github.com/CoolProp/CoolProp/issues/1206>`__ : Segmentation fault when calling get_mass_fractions() with SRK and PR
* `#1204 <https://github.com/CoolProp/CoolProp/issues/1204>`__ : Make all functions in reducing function const
* `#1203 <https://github.com/CoolProp/CoolProp/issues/1203>`__ : Allow VTPR to pass only names by setting default R_u value
* `#1202 <https://github.com/CoolProp/CoolProp/issues/1202>`__ : Better error message when UNIFAC component cannot be found
* `#1201 <https://github.com/CoolProp/CoolProp/issues/1201>`__ : Update MixtureDerivatives.cpp
* `#1199 <https://github.com/CoolProp/CoolProp/issues/1199>`__ : dalpha0_dxi is wrong
* `#1198 <https://github.com/CoolProp/CoolProp/issues/1198>`__ : Cubic CP
* `#1197 <https://github.com/CoolProp/CoolProp/issues/1197>`__ : Cubic QT_INPUTS
* `#1196 <https://github.com/CoolProp/CoolProp/pull/1196>`__ : Update CoolPropLib.def
* `#1195 <https://github.com/CoolProp/CoolProp/pull/1195>`__ : Merge VTPR
* `#1193 <https://github.com/CoolProp/CoolProp/issues/1193>`__ : REFPROP backend is missing acentric factor accessor
* `#1192 <https://github.com/CoolProp/CoolProp/issues/1192>`__ : Missing formulas for some HFO
* `#1191 <https://github.com/CoolProp/CoolProp/issues/1191>`__ : Linked states need to be updated in copy_k
* `#1190 <https://github.com/CoolProp/CoolProp/issues/1190>`__ : Problems running the VB.NET and C# wrappers
* `#1189 <https://github.com/CoolProp/CoolProp/issues/1189>`__ : Cubic backend broken for PQ calls
* `#1188 <https://github.com/CoolProp/CoolProp/issues/1188>`__ : Critical state not copying for cubics
* `#1187 <https://github.com/CoolProp/CoolProp/issues/1187>`__ : All critical points destroy density solver
* `#1185 <https://github.com/CoolProp/CoolProp/issues/1185>`__ : Add 4th order solver (Halley+)
* `#1184 <https://github.com/CoolProp/CoolProp/issues/1184>`__ : Add 4th order alphar derivatives to python
* `#1183 <https://github.com/CoolProp/CoolProp/issues/1183>`__ : QT/PQ inputs needs to polish with Newton-Raphson
* `#1182 <https://github.com/CoolProp/CoolProp/issues/1182>`__ : Add function to generate rapidjson instance from JSON string
* `#1181 <https://github.com/CoolProp/CoolProp/issues/1181>`__ : Add warning about T > Tmax for HS inputs
* `#1180 <https://github.com/CoolProp/CoolProp/issues/1180>`__ : CoolProp add-in for Excel not working on re-opened files
* `#1179 <https://github.com/CoolProp/CoolProp/issues/1179>`__ : Add derivatives of vr and Tr with respect to beta and gamma
* `#1178 <https://github.com/CoolProp/CoolProp/issues/1178>`__ : Android Wrapper Undefined Reference error with latest ndk
* `#1176 <https://github.com/CoolProp/CoolProp/issues/1176>`__ : [VTPR] mole fractions must be set before calling set_temperature
* `#1175 <https://github.com/CoolProp/CoolProp/issues/1175>`__ : Impose phase for REFPROP in low-level interface
* `#1174 <https://github.com/CoolProp/CoolProp/issues/1174>`__ : Update PHP module docs
* `#1172 <https://github.com/CoolProp/CoolProp/issues/1172>`__ : Please Help With Java Wrapper
* `#1170 <https://github.com/CoolProp/CoolProp/issues/1170>`__ : Incorrect InChI keys
* `#1169 <https://github.com/CoolProp/CoolProp/issues/1169>`__ : Issue with PropsSI on Methane-Ethane mixtures
* `#1168 <https://github.com/CoolProp/CoolProp/issues/1168>`__ : Volume translation for cubic
* `#1166 <https://github.com/CoolProp/CoolProp/issues/1166>`__ : Thermodynamic Properties of R1233zd(E)
* `#1165 <https://github.com/CoolProp/CoolProp/issues/1165>`__ : Not erroring if T < Tmin and p > ptriple
* `#1164 <https://github.com/CoolProp/CoolProp/issues/1164>`__ : REFPROP doesn't store mole fractions in phase envelope
* `#1161 <https://github.com/CoolProp/CoolProp/issues/1161>`__ : [VTPR] gE/RT needs to be multiplied by RT
* `#1158 <https://github.com/CoolProp/CoolProp/issues/1158>`__ : Retrieve phase envelope through high-level DLL
* `#1150 <https://github.com/CoolProp/CoolProp/issues/1150>`__ : IF97 backend: Wrong results for cvmass
* `#1148 <https://github.com/CoolProp/CoolProp/issues/1148>`__ : Add new EOS for MDM of Thol
* `#1146 <https://github.com/CoolProp/CoolProp/issues/1146>`__ : MEXW32 is actually 64-bit and crashes MATLAB
* `#1145 <https://github.com/CoolProp/CoolProp/issues/1145>`__ : Re-implement fundamental derivative of gas dynamics
* `#1144 <https://github.com/CoolProp/CoolProp/issues/1144>`__ : Repair use of spinodals and cubic backend
* `#1143 <https://github.com/CoolProp/CoolProp/issues/1143>`__ : PT inputs for cubics without phase specification
* `#1142 <https://github.com/CoolProp/CoolProp/issues/1142>`__ : PQ inputs very slow for cubic backends
* `#1141 <https://github.com/CoolProp/CoolProp/issues/1141>`__ : dichloroethane has the wrong CAS #
* `#1137 <https://github.com/CoolProp/CoolProp/issues/1137>`__ : Nonsensical results for mistaken inputs with INCOMP fluids
* `#1122 <https://github.com/CoolProp/CoolProp/issues/1122>`__ : Calculate density with PropsSi in Javascript
* `#1120 <https://github.com/CoolProp/CoolProp/issues/1120>`__ : Allow state generation from backend_name() return values
* `#1118 <https://github.com/CoolProp/CoolProp/issues/1118>`__ : Fix plots for cases with multiple critical points
* `#1114 <https://github.com/CoolProp/CoolProp/pull/1114>`__ : Export set_binary_interaction_double + Julia wrapper improvement
* `#1111 <https://github.com/CoolProp/CoolProp/pull/1111>`__ : Improvements to SMath wrapper error handling and some small tweaks
* `#1109 <https://github.com/CoolProp/CoolProp/pull/1109>`__ : SMath wrapper: update AssemblyInfo.cs.template
* `#1108 <https://github.com/CoolProp/CoolProp/issues/1108>`__ : SMath copyright year outdated
* `#1107 <https://github.com/CoolProp/CoolProp/pull/1107>`__ : Allow conditional build of SMath in source tree (fixes #1110)

Pull Requests merged:

* `#1283 <https://github.com/CoolProp/CoolProp/pull/1283>`__ : Add pure fluid check to VTPR
* `#1282 <https://github.com/CoolProp/CoolProp/pull/1282>`__ : Correct typo, see #1270
* `#1272 <https://github.com/CoolProp/CoolProp/pull/1272>`__ : Solves a bug in VTPR
* `#1271 <https://github.com/CoolProp/CoolProp/pull/1271>`__ : Remove possible division by 0, closes #1270
* `#1269 <https://github.com/CoolProp/CoolProp/pull/1269>`__ : SatL and SatV of type VTPR too
* `#1266 <https://github.com/CoolProp/CoolProp/issues/1266>`__ : Small fixes for VTPR
* `#1262 <https://github.com/CoolProp/CoolProp/pull/1262>`__ : Set alpha function in JSON
* `#1261 <https://github.com/CoolProp/CoolProp/pull/1261>`__ : Update CMakeLists.txt
* `#1258 <https://github.com/CoolProp/CoolProp/pull/1258>`__ : Solves a bug with cubic and mixtures
* `#1257 <https://github.com/CoolProp/CoolProp/pull/1257>`__ : Update iPhone compilation docs
* `#1239 <https://github.com/CoolProp/CoolProp/pull/1239>`__ : Shortcut VTPR when pure fluids, solves #1232
* `#1234 <https://github.com/CoolProp/CoolProp/pull/1234>`__ : Add the ability to set limits in Consistency plots
* `#1214 <https://github.com/CoolProp/CoolProp/pull/1214>`__ : Refactor exceptions in CoolPropLib.cpp close #1200
* `#1211 <https://github.com/CoolProp/CoolProp/pull/1211>`__ : Use aii_term and b0_ii from cubic
* `#1209 <https://github.com/CoolProp/CoolProp/pull/1209>`__ : Correct tau derivatives in VTPR
* `#1208 <https://github.com/CoolProp/CoolProp/pull/1208>`__ : Correct derivatives of am and test for VTPR
* `#1196 <https://github.com/CoolProp/CoolProp/pull/1196>`__ : Update CoolPropLib.def
* `#1195 <https://github.com/CoolProp/CoolProp/pull/1195>`__ : Merge VTPR
* `#1114 <https://github.com/CoolProp/CoolProp/pull/1114>`__ : Export set_binary_interaction_double + Julia wrapper improvement
* `#1111 <https://github.com/CoolProp/CoolProp/pull/1111>`__ : Improvements to SMath wrapper error handling and some small tweaks
* `#1109 <https://github.com/CoolProp/CoolProp/pull/1109>`__ : SMath wrapper: update AssemblyInfo.cs.template
* `#1107 <https://github.com/CoolProp/CoolProp/pull/1107>`__ : Allow conditional build of SMath in source tree (fixes #1110)
* `#1103 <https://github.com/CoolProp/CoolProp/pull/1103>`__ : One small tweak to Props1
* `#1101 <https://github.com/CoolProp/CoolProp/pull/1101>`__ : Add error handling to some functions, see #1096
* `#1100 <https://github.com/CoolProp/CoolProp/pull/1100>`__ : Allow cmake properly build SMath wrapper
* `#1097 <https://github.com/CoolProp/CoolProp/pull/1097>`__ : Set error string in get_parameter_information_string() and fix SMath wrapper : fixes #1096
* `#1093 <https://github.com/CoolProp/CoolProp/pull/1093>`__ : Revert part of 763d4ce to solve #1077

6.0.0
-----

New features:

* MathCAD wrapper working again (thanks to Jeff Henning)
* Added binary interaction parameters for more than 400 mixtures 
* Added a cubic backend supporting PR and SRK for some calculations
* Added new non-iterative viscosity model for a few refrigerants (especially R32 and R245fa)
* Implemented EOS for HCl, D4, ethylene oxide, and dichloroethane from M. Thol
* ... and a lot of little bugfixes (see issues)

Contributors to this release:
ibell, jowr, henningjp, bilderbuchi, dinojr, mapipolo, Mol3culo, stefann82, arashsk, pypamart, milesabarr, wahlenkus, saha84, EmiCas, Heathckliff, Tom0310, dizzux, davideziviani, paarfi

Issues Closed:

* `#1056 <https://github.com/CoolProp/CoolProp/pull/1056>`__ : Added "set_reference_state" wrapper for Mathcad and Updated Example Worksheets
* `#1053 <https://github.com/CoolProp/CoolProp/pull/1053>`__ : Align Tmax with REFPROP values
* `#1049 <https://github.com/CoolProp/CoolProp/issues/1049>`__ : apply_simple_mixing_rule should be implemented for HEOS instances
* `#1048 <https://github.com/CoolProp/CoolProp/issues/1048>`__ : Calling set_binary_interaction_double on AbstractState instance has no effect
* `#1047 <https://github.com/CoolProp/CoolProp/pull/1047>`__ : Mathcad Wrapper Updates for CoolProp 5.x and 6
* `#1044 <https://github.com/CoolProp/CoolProp/issues/1044>`__ : Manylinux build integration
* `#1041 <https://github.com/CoolProp/CoolProp/pull/1041>`__ : Fixed Minor MSVC Compiler Warnings
* `#1034 <https://github.com/CoolProp/CoolProp/issues/1034>`__ : Strange behaviour of densities at critical point
* `#1033 <https://github.com/CoolProp/CoolProp/issues/1033>`__ : Python builder issues
* `#1032 <https://github.com/CoolProp/CoolProp/issues/1032>`__ : Rewrite mixture derivatives tests to use new format
* `#1031 <https://github.com/CoolProp/CoolProp/pull/1031>`__ : Fixes STRING conflict between Mathcad library and cppformat
* `#1030 <https://github.com/CoolProp/CoolProp/issues/1030>`__ : Add pass-throughs for testing derivatives
* `#1029 <https://github.com/CoolProp/CoolProp/issues/1029>`__ : Sphinx builder
* `#1028 <https://github.com/CoolProp/CoolProp/issues/1028>`__ : ALTERNATIVE_REFPROP_PATH ignored for predefined mixtures
* `#1026 <https://github.com/CoolProp/CoolProp/issues/1026>`__ : Add REFPROP version to REFPROP comparison script
* `#1025 <https://github.com/CoolProp/CoolProp/issues/1025>`__ : Phase envelopes construction failing for example in docs 
* `#1024 <https://github.com/CoolProp/CoolProp/issues/1024>`__ : VLE calcs failing for SRK & PR backends
* `#1023 <https://github.com/CoolProp/CoolProp/issues/1023>`__ : AbstractState.update fails for mixtures containing specific refrigerants using REFPROP backend
* `#1020 <https://github.com/CoolProp/CoolProp/pull/1020>`__ : Add target_link_libraries to CMakeLists.txt
* `#1014 <https://github.com/CoolProp/CoolProp/issues/1014>`__ : Figure out how to make coolprop static library a clean cmake dependency
* `#1012 <https://github.com/CoolProp/CoolProp/issues/1012>`__ : Residual Helmholtz energy not work
* `#1011 <https://github.com/CoolProp/CoolProp/issues/1011>`__ : Update references
* `#1010 <https://github.com/CoolProp/CoolProp/issues/1010>`__ : Derivative of residual Helmholtz energy with delta
* `#1009 <https://github.com/CoolProp/CoolProp/issues/1009>`__ : Can't compute densities at the triple point
* `#1007 <https://github.com/CoolProp/CoolProp/issues/1007>`__ : 'error: key [Ar] was not found in string_to_index'
* `#1006 <https://github.com/CoolProp/CoolProp/issues/1006>`__ : Use c++14 when building on MINGW
* `#1005 <https://github.com/CoolProp/CoolProp/issues/1005>`__ : Derivative of the saturation enthalpy cair_sat = d(hsat)/dT
* `#1003 <https://github.com/CoolProp/CoolProp/issues/1003>`__ : Fix bug in Chung estimation model
* `#1002 <https://github.com/CoolProp/CoolProp/issues/1002>`__ : Add python 3.5 wheel
* `#1001 <https://github.com/CoolProp/CoolProp/issues/1001>`__ : DmolarP broken for Air
* `#1000 <https://github.com/CoolProp/CoolProp/issues/1000>`__ : Fix setting of BIP function
* `#999 <https://github.com/CoolProp/CoolProp/issues/999>`__ : Abbreviate all journal names
* `#998 <https://github.com/CoolProp/CoolProp/issues/998>`__ : Refine phase envelope better on liquid side
* `#997 <https://github.com/CoolProp/CoolProp/issues/997>`__ : Abbreviate IECR in CoolProp reference
* `#996 <https://github.com/CoolProp/CoolProp/issues/996>`__ : Update references for R245fa and R1234ze(E)
* `#995 <https://github.com/CoolProp/CoolProp/issues/995>`__ : Check double_equal in CPnumerics.h
* `#994 <https://github.com/CoolProp/CoolProp/issues/994>`__ : Find a way to simplify includes
* `#993 <https://github.com/CoolProp/CoolProp/issues/993>`__ : Test/Add example for DLL calling from C
* `#992 <https://github.com/CoolProp/CoolProp/issues/992>`__ : Fix reference for R1234ze(E) again
* `#987 <https://github.com/CoolProp/CoolProp/issues/987>`__ : Multiple EOS paper refs run together
* `#986 <https://github.com/CoolProp/CoolProp/issues/986>`__ : Air lookup in Excel v5.1.2
* `#982 <https://github.com/CoolProp/CoolProp/pull/982>`__ : Reorganize CoolPropTools.h into smaller modules
* `#981 <https://github.com/CoolProp/CoolProp/pull/981>`__ : Saturation states
* `#976 <https://github.com/CoolProp/CoolProp/pull/976>`__ : Add high-level functions to Julia wrapper
* `#975 <https://github.com/CoolProp/CoolProp/pull/975>`__ : Correct get_parameter_information_string, fixes #974
* `#973 <https://github.com/CoolProp/CoolProp/pull/973>`__ : Remove warnings when using Julia 0.4 realease
* `#971 <https://github.com/CoolProp/CoolProp/issues/971>`__ : Fix bug in PhaseEnvelopeRoutines::evaluate
* `#970 <https://github.com/CoolProp/CoolProp/issues/970>`__ : Props1SI function missing in Mathematica wrapper on OSX
* `#968 <https://github.com/CoolProp/CoolProp/pull/968>`__ : Update index.rst
* `#967 <https://github.com/CoolProp/CoolProp/issues/967>`__ : SO2 ancillaries broken
* `#964 <https://github.com/CoolProp/CoolProp/pull/964>`__ : Update index.rst
* `#963 <https://github.com/CoolProp/CoolProp/pull/963>`__ : Update index.rst
* `#962 <https://github.com/CoolProp/CoolProp/pull/962>`__ : Update sample.sce
* `#960 <https://github.com/CoolProp/CoolProp/pull/960>`__ : Update index.rst
* `#953 <https://github.com/CoolProp/CoolProp/pull/953>`__ : Remap CoolPropDbl to double
* `#952 <https://github.com/CoolProp/CoolProp/pull/952>`__ : Switch string formatting to use the cppformat library; see #907
* `#951 <https://github.com/CoolProp/CoolProp/issues/951>`__ : Allow gibbs as input to first_partial_deriv()
* `#950 <https://github.com/CoolProp/CoolProp/issues/950>`__ : Wrong units for residual entropy
* `#949 <https://github.com/CoolProp/CoolProp/issues/949>`__ : Fix {} in bibtex to protect title capitalization
* `#948 <https://github.com/CoolProp/CoolProp/issues/948>`__ : Update reference for  EOS-CG
* `#947 <https://github.com/CoolProp/CoolProp/issues/947>`__ : Add Fij to REFPROPMixtureBackend::get_binary_interaction_double
* `#945 <https://github.com/CoolProp/CoolProp/issues/945>`__ : Add EOS for R245ca
* `#944 <https://github.com/CoolProp/CoolProp/issues/944>`__ : Update reference for R1233ze(E)
* `#941 <https://github.com/CoolProp/CoolProp/issues/941>`__ : CoolProp returns same value for p_critical and p_triple for R503
* `#937 <https://github.com/CoolProp/CoolProp/issues/937>`__ : Allow ability to get refprop version
* `#934 <https://github.com/CoolProp/CoolProp/issues/934>`__ : Memory access violation on mixture update at very low pressures using tabular backend
* `#933 <https://github.com/CoolProp/CoolProp/issues/933>`__ : ValueError: Bad phase to solver_rho_Tp_SRK (CoolProp 5.1.2)
* `#932 <https://github.com/CoolProp/CoolProp/issues/932>`__ : Fix EOS reference for oxygen
* `#931 <https://github.com/CoolProp/CoolProp/issues/931>`__ : Remap CoolPropDbl to double permanently
* `#930 <https://github.com/CoolProp/CoolProp/issues/930>`__ : Phase envelopes should be begin at much lower pressure
* `#929 <https://github.com/CoolProp/CoolProp/issues/929>`__ : PT should start with Halley's method everywhere
* `#928 <https://github.com/CoolProp/CoolProp/issues/928>`__ : Add EOS for HCl, D4, ethylene oxide, and dichloroethane
* `#927 <https://github.com/CoolProp/CoolProp/issues/927>`__ : Add ability to use Henry's Law to get guesses for liquid phase composition
* `#926 <https://github.com/CoolProp/CoolProp/issues/926>`__ : hydrogen formula is wrong
* `#925 <https://github.com/CoolProp/CoolProp/issues/925>`__ : Fix HS inputs 
* `#921 <https://github.com/CoolProp/CoolProp/issues/921>`__ : Tabular calcs with mixtures often return Dew T< Bubble T using PQ input pair
* `#920 <https://github.com/CoolProp/CoolProp/issues/920>`__ : Can't find temperature at pressure and entropy
* `#917 <https://github.com/CoolProp/CoolProp/issues/917>`__ : Fix errors in docs
* `#907 <https://github.com/CoolProp/CoolProp/issues/907>`__ : Replace string formatting with C++ format library
* `#905 <https://github.com/CoolProp/CoolProp/issues/905>`__ : Using conda recipes
* `#885 <https://github.com/CoolProp/CoolProp/issues/885>`__ : Duplicate critical points found 
* `#854 <https://github.com/CoolProp/CoolProp/issues/854>`__ : Coolprop R448A, R449A or R450A
* `#816 <https://github.com/CoolProp/CoolProp/issues/816>`__ : Issue with viscosity of R245FA
* `#808 <https://github.com/CoolProp/CoolProp/issues/808>`__ : Implement tangent plane distance
* `#665 <https://github.com/CoolProp/CoolProp/issues/665>`__ : Viscosity convergence issue
* `#279 <https://github.com/CoolProp/CoolProp/issues/279>`__ : Rebuild MathCAD wrapper with v5 support
* `#186 <https://github.com/CoolProp/CoolProp/issues/186>`__ : Convert cubics to HE

Pull Requests merged:

* `#1062 <https://github.com/CoolProp/CoolProp/pull/1062>`__ : Export first_partial_deriv, see #946 #1062
* `#1056 <https://github.com/CoolProp/CoolProp/pull/1056>`__ : Added "set_reference_state" wrapper for Mathcad and Updated Example Worksheets
* `#1053 <https://github.com/CoolProp/CoolProp/pull/1053>`__ : Align Tmax with REFPROP values
* `#1047 <https://github.com/CoolProp/CoolProp/pull/1047>`__ : Mathcad Wrapper Updates for CoolProp 5.x and 6
* `#1041 <https://github.com/CoolProp/CoolProp/pull/1041>`__ : Fixed Minor MSVC Compiler Warnings
* `#1031 <https://github.com/CoolProp/CoolProp/pull/1031>`__ : Fixes STRING conflict between Mathcad library and cppformat
* `#1020 <https://github.com/CoolProp/CoolProp/pull/1020>`__ : Add target_link_libraries to CMakeLists.txt
* `#982 <https://github.com/CoolProp/CoolProp/pull/982>`__ : Reorganize CoolPropTools.h into smaller modules
* `#981 <https://github.com/CoolProp/CoolProp/pull/981>`__ : Saturation states
* `#976 <https://github.com/CoolProp/CoolProp/pull/976>`__ : Add high-level functions to Julia wrapper
* `#975 <https://github.com/CoolProp/CoolProp/pull/975>`__ : Correct get_parameter_information_string, fixes #974
* `#973 <https://github.com/CoolProp/CoolProp/pull/973>`__ : Remove warnings when using Julia 0.4 realease
* `#968 <https://github.com/CoolProp/CoolProp/pull/968>`__ : Update index.rst
* `#964 <https://github.com/CoolProp/CoolProp/pull/964>`__ : Update index.rst
* `#963 <https://github.com/CoolProp/CoolProp/pull/963>`__ : Update index.rst
* `#962 <https://github.com/CoolProp/CoolProp/pull/962>`__ : Update sample.sce
* `#960 <https://github.com/CoolProp/CoolProp/pull/960>`__ : Update index.rst
* `#953 <https://github.com/CoolProp/CoolProp/pull/953>`__ : Remap CoolPropDbl to double
* `#952 <https://github.com/CoolProp/CoolProp/pull/952>`__ : Switch string formatting to use the cppformat library; see #907

5.1.2
-----

New features:

* Android wrapper available
* Javascript interface extended to export AbstractState and some functions
* Fixed a wide range of issues with tables
* ... and a lot of little bugfixes (see issues)

Issues Closed:

* `#914 <https://github.com/CoolProp/CoolProp/issues/914>`__ : Tabular ammonia calc yields very different results using TTSE vs. bicubic, including non-physical and NaN quantities
* `#909 <https://github.com/CoolProp/CoolProp/issues/909>`__ : Fortran wrapper on Win...still unable to run it!
* `#906 <https://github.com/CoolProp/CoolProp/issues/906>`__ : Add DOI for Novec649
* `#904 <https://github.com/CoolProp/CoolProp/issues/904>`__ : Deuterium reference has wrong year
* `#903 <https://github.com/CoolProp/CoolProp/issues/903>`__ : Some BibTeX keys need updating
* `#902 <https://github.com/CoolProp/CoolProp/issues/902>`__ : Trap errors in get_BibTeXKey and throw
* `#901 <https://github.com/CoolProp/CoolProp/issues/901>`__ : Viscosity of some incompressibles off by a factor of 100 and 1000
* `#899 <https://github.com/CoolProp/CoolProp/issues/899>`__ : Cp, Cv, speed_sound cannot be calculated with QT inputs (Q=0 or 1) and tabular backends
* `#897 <https://github.com/CoolProp/CoolProp/issues/897>`__ : Update DEF for new AbstractState functions
* `#896 <https://github.com/CoolProp/CoolProp/pull/896>`__ : Tabular refactor
* `#894 <https://github.com/CoolProp/CoolProp/issues/894>`__ : License on homepage
* `#889 <https://github.com/CoolProp/CoolProp/issues/889>`__ :  MSVCP100.dll and MSVCR100.dll dependency issue...
* `#888 <https://github.com/CoolProp/CoolProp/issues/888>`__ : Multi-output library function
* `#886 <https://github.com/CoolProp/CoolProp/issues/886>`__ : ALTERNATE_REFPROP_PATH ignored in low-level interface
* `#882 <https://github.com/CoolProp/CoolProp/issues/882>`__ : Tabular backends and phase specification
* `#880 <https://github.com/CoolProp/CoolProp/issues/880>`__ : low-level interface MATLAB using shared library
* `#871 <https://github.com/CoolProp/CoolProp/issues/871>`__ : Issues with Cp, Cv, u, and viscosity with QT_INPUTS where Q=0 or 1 (xxx&REFPROP backend)
* `#869 <https://github.com/CoolProp/CoolProp/issues/869>`__ : Fix javascript builder on buildbot
* `#868 <https://github.com/CoolProp/CoolProp/issues/868>`__ : Fix fortran builds on buildbot
* `#865 <https://github.com/CoolProp/CoolProp/issues/865>`__ : Hide tabular generation outputs when debug_level=0
* `#859 <https://github.com/CoolProp/CoolProp/issues/859>`__ : Windows wrapper for Octave not working for v 4.0
* `#853 <https://github.com/CoolProp/CoolProp/issues/853>`__ : Problem with linking shared libraries using Code::Blocks and CoolProp
* `#849 <https://github.com/CoolProp/CoolProp/issues/849>`__ : Tidy up references in online docs
* `#848 <https://github.com/CoolProp/CoolProp/issues/848>`__ : PropsSImulti in Python
* `#845 <https://github.com/CoolProp/CoolProp/issues/845>`__ : Tabular calculations fail with message "Unable to bisect segmented vector slice..."
* `#844 <https://github.com/CoolProp/CoolProp/issues/844>`__ : failure in calculation enthalpy for water
* `#843 <https://github.com/CoolProp/CoolProp/issues/843>`__ : Calling AbstractState.update() using Dmass_P input pair causes stack overflow in tabular backends
* `#842 <https://github.com/CoolProp/CoolProp/issues/842>`__ : Wrong enthalpy calculation for SES36
* `#841 <https://github.com/CoolProp/CoolProp/issues/841>`__ : R1233zd(E) reference
* `#840 <https://github.com/CoolProp/CoolProp/issues/840>`__ : Failure to calculate any state using input pair QT_INPUTS with backend TTSE&REFPROP
* `#838 <https://github.com/CoolProp/CoolProp/issues/838>`__ : Request: implement a configuration variable to specify directory for tabular interpolation data
* `#837 <https://github.com/CoolProp/CoolProp/issues/837>`__ : Exceptions thrown when getting/setting MAXIMUM_TABLE_DIRECTORY_SIZE_IN_GB configuration setting
* `#835 <https://github.com/CoolProp/CoolProp/issues/835>`__ : Request: CoolProp.AbstractState.first_saturation_deriv wrapped in CoolPropLib.h
* `#831 <https://github.com/CoolProp/CoolProp/issues/831>`__ : Predefined mixtures fail for BICUBIC&REFPROP backend
* `#826 <https://github.com/CoolProp/CoolProp/issues/826>`__ : Unit conversion problem somewhere in Bicubic backend for enthalpy
* `#825 <https://github.com/CoolProp/CoolProp/issues/825>`__ : PQ_with_guesses assumes bubble point
* `#824 <https://github.com/CoolProp/CoolProp/issues/824>`__ : C-Sharp Wrapper AbstractState mole_fractions_liquid
* `#823 <https://github.com/CoolProp/CoolProp/issues/823>`__ : Documentation for use of static libraries is unclear
* `#822 <https://github.com/CoolProp/CoolProp/issues/822>`__ : Request: PropsSI Inputs of D and Q
* `#821 <https://github.com/CoolProp/CoolProp/issues/821>`__ : Fix pip command for nightly
* `#820 <https://github.com/CoolProp/CoolProp/issues/820>`__ : Add cmake option to generate Android .so library
* `#819 <https://github.com/CoolProp/CoolProp/issues/819>`__ : Expose phase envelope calculations in javascript
* `#814 <https://github.com/CoolProp/CoolProp/issues/814>`__ : saturated_liquid/vapor_keyed_output for tabular backend
* `#812 <https://github.com/CoolProp/CoolProp/issues/812>`__ : Add ability to retrieve mass fractions
* `#810 <https://github.com/CoolProp/CoolProp/issues/810>`__ : Python builds crash on Windows
* `#809 <https://github.com/CoolProp/CoolProp/issues/809>`__ : Implement fluid_param_string in python
* `#807 <https://github.com/CoolProp/CoolProp/issues/807>`__ : Return all critical points
* `#805 <https://github.com/CoolProp/CoolProp/issues/805>`__ : Coolprop function like Refprop Excel Fluidstring Function for mixtures
* `#804 <https://github.com/CoolProp/CoolProp/issues/804>`__ : Allow disabling parameter estimation in REFPROP
* `#802 <https://github.com/CoolProp/CoolProp/issues/802>`__ : Error with two-phase DT inputs for R134a
* `#800 <https://github.com/CoolProp/CoolProp/issues/800>`__ : Add access to contributions to viscosity and conductivity
* `#799 <https://github.com/CoolProp/CoolProp/issues/799>`__ : Add access to conformal state solver in AbstractState
* `#798 <https://github.com/CoolProp/CoolProp/issues/798>`__ : Add linear and Lorentz-Berthelot mixing rules
* `#796 <https://github.com/CoolProp/CoolProp/issues/796>`__ : Add SATTP guess implementation
* `#795 <https://github.com/CoolProp/CoolProp/issues/795>`__ : Provide swigged MATLAB wrapper code
* `#793 <https://github.com/CoolProp/CoolProp/issues/793>`__ : Set interaction parameters in REFPROP through CoolProp
* `#792 <https://github.com/CoolProp/CoolProp/issues/792>`__ : Allow possibility to set interaction parameters even if the mixture isn't already included
* `#789 <https://github.com/CoolProp/CoolProp/issues/789>`__ : Make sure all phases are calculated correctly for BICUBIC&HEOS backend
* `#788 <https://github.com/CoolProp/CoolProp/issues/788>`__ : Make sure all phases are calculated correctly for HEOS backend
* `#786 <https://github.com/CoolProp/CoolProp/issues/786>`__ : Implement conductivity for pentanes
* `#785 <https://github.com/CoolProp/CoolProp/issues/785>`__ : Implement viscosity for Toluene
* `#784 <https://github.com/CoolProp/CoolProp/issues/784>`__ : Add docs for get/set config functions
* `#783 <https://github.com/CoolProp/CoolProp/issues/783>`__ : Failure in PsychScript
* `#777 <https://github.com/CoolProp/CoolProp/issues/777>`__ : No input passed with PT_INPUTS and tabular backed
* `#776 <https://github.com/CoolProp/CoolProp/issues/776>`__ : Fix docs for IF97 backend
* `#773 <https://github.com/CoolProp/CoolProp/issues/773>`__ : Missing files in LabVIEW wrapper folder or documentation needed
* `#772 <https://github.com/CoolProp/CoolProp/issues/772>`__ : Acentric factor of air
* `#770 <https://github.com/CoolProp/CoolProp/issues/770>`__ : Make clear() overridable / clear Helmholtz cache
* `#769 <https://github.com/CoolProp/CoolProp/issues/769>`__ : Improve docs for second partial derivatives
* `#768 <https://github.com/CoolProp/CoolProp/issues/768>`__ : Fix solver for first criticality contour crossing
* `#767 <https://github.com/CoolProp/CoolProp/issues/767>`__ : When tracing criticality contour, make sure that delta is always increasing
* `#764 <https://github.com/CoolProp/CoolProp/issues/764>`__ : Add `calc_speed_sound` to tabular backend
* `#763 <https://github.com/CoolProp/CoolProp/issues/763>`__ : Add and implement all phase functions to tabular backends
* `#762 <https://github.com/CoolProp/CoolProp/issues/762>`__ : Temperature with `HmassP_INPUTS` with twophase fluid and tabular
* `#761 <https://github.com/CoolProp/CoolProp/issues/761>`__ : Add auto-generated docs for configuration variables
* `#760 <https://github.com/CoolProp/CoolProp/issues/760>`__ : Add `surface tension` to tabular backend
* `#759 <https://github.com/CoolProp/CoolProp/issues/759>`__ : Add comprehensive docs for REFPROP interface
* `#757 <https://github.com/CoolProp/CoolProp/issues/757>`__ : Cannot evaluate PT (or PH?) below p_triple
* `#756 <https://github.com/CoolProp/CoolProp/issues/756>`__ : HAPropsSI does not converge for T= 299.8 K
* `#754 <https://github.com/CoolProp/CoolProp/issues/754>`__ : Failure with sat derivative with QT and tables
* `#753 <https://github.com/CoolProp/CoolProp/issues/753>`__ : Relative humidity calculation error
* `#751 <https://github.com/CoolProp/CoolProp/issues/751>`__ : D-P is far slower than it should be
* `#750 <https://github.com/CoolProp/CoolProp/issues/750>`__ : Invalid index to calc_first_saturation_deriv in TabularBackends
* `#747 <https://github.com/CoolProp/CoolProp/issues/747>`__ : Plotting example on coolprop.org does not work - potentially related to issue #351
* `#746 <https://github.com/CoolProp/CoolProp/issues/746>`__ : Implement viscosity models for HFO (ECS?)
* `#745 <https://github.com/CoolProp/CoolProp/issues/745>`__ : Undocumented high level interface for saturation derivatives
* `#742 <https://github.com/CoolProp/CoolProp/issues/742>`__ : Expedite the D+Y flash routines
* `#741 <https://github.com/CoolProp/CoolProp/issues/741>`__ : Expedite the single-phase T+Y flash routines
* `#740 <https://github.com/CoolProp/CoolProp/issues/740>`__ : HapropsSI("T", "B", 299.15, "R", 0, "P", 101325) lead to an error
* `#739 <https://github.com/CoolProp/CoolProp/issues/739>`__ : Quality-related updates with tabular backend
* `#738 <https://github.com/CoolProp/CoolProp/issues/738>`__ : TTSE ranges
* `#737 <https://github.com/CoolProp/CoolProp/issues/737>`__ : Missing bib entry IAPWS-SurfaceTension-1994
* `#735 <https://github.com/CoolProp/CoolProp/issues/735>`__ : phase is wrong for water at STP
* `#734 <https://github.com/CoolProp/CoolProp/issues/734>`__ : F is missing from mixture interaction parameters on the web
* `#733 <https://github.com/CoolProp/CoolProp/issues/733>`__ : Typo in excess term in mixture docs
* `#731 <https://github.com/CoolProp/CoolProp/issues/731>`__ : Add EOS for Novec 649 from McLinden
* `#730 <https://github.com/CoolProp/CoolProp/issues/730>`__ : Merge references from paper about CoolProp into main bib file
* `#727 <https://github.com/CoolProp/CoolProp/issues/727>`__ : HapropsSI("T", "B", 299.15, "R", 0, "P", 101325) lead to an error
* `#726 <https://github.com/CoolProp/CoolProp/issues/726>`__ : Improve caching of derivative terms when using mixtures
* `#725 <https://github.com/CoolProp/CoolProp/issues/725>`__ : Implement dipole moment

5.1.1
-----

New features:

* A wrapper for the R language
* Tabular integration with tables from REFPROP only for now
* The Python wrapper is now also available on binstar: https://anaconda.org/CoolProp/coolprop
* ... and a lot of little bugfixes (see issues)

Issues Closed:

* `#724 <https://github.com/CoolProp/CoolProp/issues/724>`__ : Gibbs not working as output (mass or molar)
* `#722 <https://github.com/CoolProp/CoolProp/issues/722>`__ : Predefined mixtures crash python
* `#721 <https://github.com/CoolProp/CoolProp/issues/721>`__ : v5.1.1
* `#714 <https://github.com/CoolProp/CoolProp/issues/714>`__ : Possible error in isobaric thermal expansion coefficient
* `#713 <https://github.com/CoolProp/CoolProp/issues/713>`__ : Bicubic backend and first_saturation_deriv
* `#712 <https://github.com/CoolProp/CoolProp/issues/712>`__ : Expose saturation derivatives from PropsSI [wishlist]
* `#708 <https://github.com/CoolProp/CoolProp/issues/708>`__ : CoolPropsetup.m needs to be installed
* `#707 <https://github.com/CoolProp/CoolProp/issues/707>`__ : conda builds
* `#703 <https://github.com/CoolProp/CoolProp/issues/703>`__ : 2/ HapropsSI ( "T" , "B" , ValueB, "W" , 0 , "P" , 101325) lead to an error
* `#702 <https://github.com/CoolProp/CoolProp/issues/702>`__ : 1 : HapropsSI ( "T" , "H" , ValueH, "W" , 0 , "P" , 101325) lead to an error
* `#700 <https://github.com/CoolProp/CoolProp/issues/700>`__ : If git is not found, still compile properly
* `#699 <https://github.com/CoolProp/CoolProp/issues/699>`__ : Fugacity using Python wrapper
* `#697 <https://github.com/CoolProp/CoolProp/issues/697>`__ : Get State (old-style) class working with predefined mixtures
* `#696 <https://github.com/CoolProp/CoolProp/issues/696>`__ : cp0 broken for tabular backends
* `#695 <https://github.com/CoolProp/CoolProp/issues/695>`__ : Problem with reference state
* `#691 <https://github.com/CoolProp/CoolProp/issues/691>`__ : variable names for second_partial_deriv
* `#688 <https://github.com/CoolProp/CoolProp/issues/688>`__ : PropsSI in saturation region
* `#685 <https://github.com/CoolProp/CoolProp/issues/685>`__ : Problem with Hazard output
* `#684 <https://github.com/CoolProp/CoolProp/issues/684>`__ : some problem and questions for calc in Excel
* `#681 <https://github.com/CoolProp/CoolProp/issues/681>`__ : Mix call failure after release update
* `#680 <https://github.com/CoolProp/CoolProp/issues/680>`__ : Tabular backend data range too small for (P,H) inputs and R245fa
* `#675 <https://github.com/CoolProp/CoolProp/issues/675>`__ : Get consistency plots working with Tabular backends
* `#674 <https://github.com/CoolProp/CoolProp/issues/674>`__ : QT inputs do not work for Tabular backends
* `#673 <https://github.com/CoolProp/CoolProp/issues/673>`__ : Mass-based saturation derivatives not supported
* `#672 <https://github.com/CoolProp/CoolProp/issues/672>`__ : Tabular methods returns hmolar for smolar for saturation
* `#671 <https://github.com/CoolProp/CoolProp/issues/671>`__ : MATLAB on OSX cannot load REFPROP
* `#670 <https://github.com/CoolProp/CoolProp/issues/670>`__ : Low-Level interfacing with MATLAB
* `#668 <https://github.com/CoolProp/CoolProp/issues/668>`__ : R wrapper
* `#664 <https://github.com/CoolProp/CoolProp/issues/664>`__ : Re-enable triple point for REFPROP backend for mixtures
* `#663 <https://github.com/CoolProp/CoolProp/issues/663>`__ : Vapor mass quality = 1 generates error for pseudo-pures
* `#662 <https://github.com/CoolProp/CoolProp/issues/662>`__ : Write function to determine phase after an update with PT and a guess for rho
* `#661 <https://github.com/CoolProp/CoolProp/issues/661>`__ : Predefined mixtures not working properly with Tabular backends
* `#660 <https://github.com/CoolProp/CoolProp/issues/660>`__ : T,X and PS, PD, PU not working with BICUBIC, but does with TTSE
* `#659 <https://github.com/CoolProp/CoolProp/issues/659>`__ : Add "PIP" as parameter
* `#658 <https://github.com/CoolProp/CoolProp/issues/658>`__ : Implement PIP for REFPROP
* `#657 <https://github.com/CoolProp/CoolProp/issues/657>`__ : Describe how to call REFPROP
* `#654 <https://github.com/CoolProp/CoolProp/issues/654>`__ : Add ability to calculate Ideal curves
* `#653 <https://github.com/CoolProp/CoolProp/issues/653>`__ : Implement update_with_guesses for P,T for REFPROP backend
* `#652 <https://github.com/CoolProp/CoolProp/issues/652>`__ : Implement solver for "true" critical point using REFPROP
* `#650 <https://github.com/CoolProp/CoolProp/issues/650>`__ : MATLAB examples not on website
* `#648 <https://github.com/CoolProp/CoolProp/issues/648>`__ : Link to examples broken
* `#647 <https://github.com/CoolProp/CoolProp/issues/647>`__ : Implement the new REFPROP header file and make necessary changes
* `#646 <https://github.com/CoolProp/CoolProp/issues/646>`__ : Add B,C virial coefficients for REFPROP backend
* `#645 <https://github.com/CoolProp/CoolProp/issues/645>`__ : PQ_INPUTS don't work with TTSE backend
* `#644 <https://github.com/CoolProp/CoolProp/issues/644>`__ : Get first_two_phase_deriv working with Tabular backends
* `#641 <https://github.com/CoolProp/CoolProp/issues/641>`__ : Install psyrc file
* `#640 <https://github.com/CoolProp/CoolProp/issues/640>`__ : Expose saturation_ancillary equation through python
* `#639 <https://github.com/CoolProp/CoolProp/issues/639>`__ : Incorrect error when non two-phase inputs to two-phase deriv
* `#638 <https://github.com/CoolProp/CoolProp/issues/638>`__ : Heavy Water Viscosity Unavailable
* `#636 <https://github.com/CoolProp/CoolProp/issues/636>`__ : Error surface tension in CoolProp v5.1.0
* `#635 <https://github.com/CoolProp/CoolProp/issues/635>`__ : Implement first_saturation_deriv for TTSE/BICUBIC
* `#631 <https://github.com/CoolProp/CoolProp/issues/631>`__ : Methane conductivity
* `#630 <https://github.com/CoolProp/CoolProp/issues/630>`__ : Make HS use DH rather than PH
* `#629 <https://github.com/CoolProp/CoolProp/issues/629>`__ : Handle PT inputs around saturation in a better way with BICUBIC
* `#628 <https://github.com/CoolProp/CoolProp/issues/628>`__ : Dry air enthalpy
* `#627 <https://github.com/CoolProp/CoolProp/issues/627>`__ : Test that H and S are the same for all the state points
* `#626 <https://github.com/CoolProp/CoolProp/issues/626>`__ : Improve docs for low-level interface
* `#622 <https://github.com/CoolProp/CoolProp/issues/622>`__ : TTSE fails around saturated liquid
* `#617 <https://github.com/CoolProp/CoolProp/issues/617>`__ : Block Tabular backend use with PropsSI somehow

5.1.0
-----

New features:

* Tabular interpolation using TTSE or Bicubic interpolation (https://coolprop.org/coolprop/Tabular.html)
* Equation of state for heavy water
* Added IF97 backend for industrial formulation for properties of pure water
* Lots of little bugfixes (see issues)

Issues Closed:

* `#624 <https://github.com/CoolProp/CoolProp/issues/624>`__ : Stability in two-phase region
* `#621 <https://github.com/CoolProp/CoolProp/issues/621>`__ : TTSE Input Param (Water)
* `#620 <https://github.com/CoolProp/CoolProp/issues/620>`__ : TTSE Problem (Water)
* `#618 <https://github.com/CoolProp/CoolProp/issues/618>`__ : H,S not working for pseudo-pure
* `#615 <https://github.com/CoolProp/CoolProp/issues/615>`__ : Ammonia T-P saturation calculation deviation
* `#614 <https://github.com/CoolProp/CoolProp/pull/614>`__ : Typos in parameter descriptions.
* `#612 <https://github.com/CoolProp/CoolProp/pull/612>`__ : Added missing cell "Input/Output" for enthalpy row.
* `#611 <https://github.com/CoolProp/CoolProp/issues/611>`__ : Splined Output Doubt
* `#609 <https://github.com/CoolProp/CoolProp/issues/609>`__ : Some Windows builds fail (error removing non-existent directory)
* `#608 <https://github.com/CoolProp/CoolProp/issues/608>`__ : MinGW builds fail
* `#605 <https://github.com/CoolProp/CoolProp/issues/605>`__ : CMake changes
* `#602 <https://github.com/CoolProp/CoolProp/issues/602>`__ : TTSE fails for two-phase H,P with heavy water
* `#601 <https://github.com/CoolProp/CoolProp/issues/601>`__ : Benzene conductivity bibtex is wrong
* `#599 <https://github.com/CoolProp/CoolProp/issues/599>`__ : Something is messed up with water properties
* `#595 <https://github.com/CoolProp/CoolProp/issues/595>`__ : add DOIs to bibliography
* `#591 <https://github.com/CoolProp/CoolProp/issues/591>`__ : Request for extension: table of quantities in the documentation for HAPropsSI like for PropsSI
* `#588 <https://github.com/CoolProp/CoolProp/issues/588>`__ : matplotlib and numpy should not be explicit dependencies
* `#586 <https://github.com/CoolProp/CoolProp/issues/586>`__ : HAProps humidity ratio calculation issue
* `#585 <https://github.com/CoolProp/CoolProp/issues/585>`__ : HAProps at low humidity ratio
* `#584 <https://github.com/CoolProp/CoolProp/issues/584>`__ : [Tabular] pure fluid AbstractState returns the wrong mole fractions
* `#583 <https://github.com/CoolProp/CoolProp/issues/583>`__ : Development docs only available on dreamhosters
* `#579 <https://github.com/CoolProp/CoolProp/issues/579>`__ : Issue with Excel Wrapper for Coolprop for OS X Excel 2011
* `#578 <https://github.com/CoolProp/CoolProp/issues/578>`__ : Update examples to show how to call TTSE and BICUBIC backends
* `#577 <https://github.com/CoolProp/CoolProp/issues/577>`__ : Unicode characters in bibtex not being escaped properly
* `#575 <https://github.com/CoolProp/CoolProp/issues/575>`__ : Phase envelopes should be able to be constructed for pure fluids too
* `#574 <https://github.com/CoolProp/CoolProp/issues/574>`__ : Methane (and pentane) transport properties
* `#573 <https://github.com/CoolProp/CoolProp/issues/573>`__ : Bug in derivatives from Matlab
* `#570 <https://github.com/CoolProp/CoolProp/issues/570>`__ : Implement EOS for heavy water
* `#569 <https://github.com/CoolProp/CoolProp/issues/569>`__ : REFPROP SPLNval for rhomolar_vap wrong
* `#568 <https://github.com/CoolProp/CoolProp/issues/568>`__ : Reference of state not working for Refprop backend
* `#567 <https://github.com/CoolProp/CoolProp/issues/567>`__ : Add IF97 Backend
* `#566 <https://github.com/CoolProp/CoolProp/issues/566>`__ : Retrieve phase envelopes from REFPROP using SPLNVAL function
* `#564 <https://github.com/CoolProp/CoolProp/issues/564>`__ : Molecular Formulas as Trivial Property
* `#562 <https://github.com/CoolProp/CoolProp/issues/562>`__ : Add docs about how to set the reference state
* `#556 <https://github.com/CoolProp/CoolProp/issues/556>`__ : [Tabular] Saturation curves for mixtures
* `#555 <https://github.com/CoolProp/CoolProp/issues/555>`__ : [Tabular] Re-enable the PHI0dll function for REFPROP
* `#552 <https://github.com/CoolProp/CoolProp/issues/552>`__ : IsFluidType function
* `#549 <https://github.com/CoolProp/CoolProp/issues/549>`__ : Implement up to 4th order derivatives of all Helmholtz terms (except SAFT)
* `#548 <https://github.com/CoolProp/CoolProp/issues/548>`__ : Problem with HAPropsSI
* `#546 <https://github.com/CoolProp/CoolProp/pull/546>`__ : Small speed enhancement for Julia wrapper
* `#541 <https://github.com/CoolProp/CoolProp/pull/541>`__ : Update CoolProp.jl
* `#540 <https://github.com/CoolProp/CoolProp/issues/540>`__ : Update CoolProp.jl
* `#539 <https://github.com/CoolProp/CoolProp/issues/539>`__ : Add SATTP to REFPROP wrapper
* `#537 <https://github.com/CoolProp/CoolProp/issues/537>`__ : [Tabular] rebuild tables if limits (especially enthalpies) have shifted
* `#536 <https://github.com/CoolProp/CoolProp/pull/536>`__ : Add low level interface to Julia wrapper as discussed in #534 + Fixes #497
* `#535 <https://github.com/CoolProp/CoolProp/issues/535>`__ : When using high-level wrapper of low-level interface, errors don't bubble properly
* `#534 <https://github.com/CoolProp/CoolProp/pull/534>`__ : Add error handling to Julia's wrapper
* `#532 <https://github.com/CoolProp/CoolProp/pull/532>`__ : More Coverity cleanups
* `#530 <https://github.com/CoolProp/CoolProp/issues/530>`__ : When reference state is changed, reducing/critical and hs_anchor states need to be changed
* `#529 <https://github.com/CoolProp/CoolProp/pull/529>`__ : First bunch of Coverity Scan static analysis warning fixes
* `#528 <https://github.com/CoolProp/CoolProp/issues/528>`__ : PQ Flash Failure for CO2+Water
* `#527 <https://github.com/CoolProp/CoolProp/issues/527>`__ : Silence all output to screen when building phase envelopes
* `#526 <https://github.com/CoolProp/CoolProp/issues/526>`__ : When building phase envelopes, stop when the composition is almost pure
* `#524 <https://github.com/CoolProp/CoolProp/issues/524>`__ : set_reference_state does not create expected output
* `#523 <https://github.com/CoolProp/CoolProp/issues/523>`__ : error: thermal conductivity R32:  _phase is unknown
* `#522 <https://github.com/CoolProp/CoolProp/issues/522>`__ : [Tabular] Implement solver when one of the inputs is not a native input
* `#521 <https://github.com/CoolProp/CoolProp/issues/521>`__ : [Tabular] Fix derivatives, and c_p
* `#520 <https://github.com/CoolProp/CoolProp/issues/520>`__ : [Tabular] Fix transport properties
* `#519 <https://github.com/CoolProp/CoolProp/issues/519>`__ : [Tabular] Fix cells close to the saturation curves
* `#518 <https://github.com/CoolProp/CoolProp/pull/518>`__ : Tabular methods implemented
* `#517 <https://github.com/CoolProp/CoolProp/issues/517>`__ : Isobaric expansion coefficient is not implemented
* `#516 <https://github.com/CoolProp/CoolProp/issues/516>`__ : [Tabular] Actually zip up the tables using zlib
* `#515 <https://github.com/CoolProp/CoolProp/pull/515>`__ : Kill off the CRT deprecate warning (#512)
* `#513 <https://github.com/CoolProp/CoolProp/pull/513>`__ : Primitive structures simplification attempt 2
* `#512 <https://github.com/CoolProp/CoolProp/issues/512>`__ : Kill off the CRT deprecate warning
* `#511 <https://github.com/CoolProp/CoolProp/issues/511>`__ : Python version should be 5.1.0dev, not just 5.1.0
* `#508 <https://github.com/CoolProp/CoolProp/issues/508>`__ : Add a ways of using the shared_ptr directly through shared library
* `#507 <https://github.com/CoolProp/CoolProp/issues/507>`__ : Add possibility to disable a backend at compile-time
* `#506 <https://github.com/CoolProp/CoolProp/issues/506>`__ : [Tabular] Add docs for TTSE and bicubic usage
* `#497 <https://github.com/CoolProp/CoolProp/issues/497>`__ : Julia and C++ Low Level Interface for faster Computation
* `#490 <https://github.com/CoolProp/CoolProp/issues/490>`__ : Add partial pressure of water as an output in HAPropsSI
* `#481 <https://github.com/CoolProp/CoolProp/issues/481>`__ : A bug is found when pressure approximates Critical Pressure for Air
* `#455 <https://github.com/CoolProp/CoolProp/issues/455>`__ : HS Inputs in PropsSI function working in two-phase region?
* `#297 <https://github.com/CoolProp/CoolProp/issues/297>`__ : Call matlab script from command line, with no window, catching errors, and never going interactive
* `#296 <https://github.com/CoolProp/CoolProp/issues/296>`__ : Update examples for v5
* `#262 <https://github.com/CoolProp/CoolProp/issues/262>`__ : Re-implement tabular methods
* `#43 <https://github.com/CoolProp/CoolProp/issues/43>`__ : [Tabular] Warn about tabular folder size

5.0.8
-----

New features:

* Added a Smath Studio native wrapper (thanks to Mike Kaganski for all his help)
* Lots of little cleanups to the code (thanks to Mike Kaganski)

Issues Closed:

* `#510 <https://github.com/CoolProp/CoolProp/pull/510>`__ : const, ref and iterator optimization
* `#509 <https://github.com/CoolProp/CoolProp/pull/509>`__ : Exceptions restructured
* `#505 <https://github.com/CoolProp/CoolProp/issues/505>`__ : AbstractState in python should implement phase() function
* `#504 <https://github.com/CoolProp/CoolProp/pull/504>`__ : More ref args
* `#503 <https://github.com/CoolProp/CoolProp/issues/503>`__ : Add compressibility factor for humid air
* `#502 <https://github.com/CoolProp/CoolProp/issues/502>`__ : thread_local broken on OSX
* `#501 <https://github.com/CoolProp/CoolProp/pull/501>`__ : thread_local: one more (hopefully portable) attempt
* `#500 <https://github.com/CoolProp/CoolProp/pull/500>`__ : Fix directory size calculations
* `#499 <https://github.com/CoolProp/CoolProp/pull/499>`__ : Longdouble remap
* `#498 <https://github.com/CoolProp/CoolProp/issues/498>`__ : HAProp - Conductivity & Viscosity
* `#496 <https://github.com/CoolProp/CoolProp/pull/496>`__ : Implement checking of directory size
* `#495 <https://github.com/CoolProp/CoolProp/pull/495>`__ : CoolPropDbl
* `#493 <https://github.com/CoolProp/CoolProp/pull/493>`__ : Avoid copying of parameters; some fixes for _HAPropsSI_inputs
* `#492 <https://github.com/CoolProp/CoolProp/issues/492>`__ : Add docs for Low-Level Interface
* `#488 <https://github.com/CoolProp/CoolProp/pull/488>`__ : Some more static analyser warning fixes
* `#487 <https://github.com/CoolProp/CoolProp/issues/487>`__ : Cannot use REFPROP to get reducing state variables
* `#485 <https://github.com/CoolProp/CoolProp/issues/485>`__ : Rewrite HAPropsSI to call _HAPropsSI
* `#484 <https://github.com/CoolProp/CoolProp/issues/484>`__ : Kill off all warnings in 64-bit compilation
* `#483 <https://github.com/CoolProp/CoolProp/issues/483>`__ : Problems noted by VS2013 static analysis
* `#479 <https://github.com/CoolProp/CoolProp/issues/479>`__ : RelativeHumidity simplification
* `#478 <https://github.com/CoolProp/CoolProp/pull/478>`__ : Julia 0.3 wrapper
* `#476 <https://github.com/CoolProp/CoolProp/issues/476>`__ : buildbot failure messages don't have the correct URL
* `#473 <https://github.com/CoolProp/CoolProp/issues/473>`__ : Wrapper for Julia 0.3
* `#472 <https://github.com/CoolProp/CoolProp/issues/472>`__ : Fix potential buffer overflow with get_parameter_information_string
* `#471 <https://github.com/CoolProp/CoolProp/issues/471>`__ : Document which inputs are possible in Props1SI
* `#470 <https://github.com/CoolProp/CoolProp/issues/470>`__ : Consider evaluating water at Tdb,p for transport properties in humid air
* `#469 <https://github.com/CoolProp/CoolProp/issues/469>`__ : Initialize fluids in HAProps_Aux
* `#468 <https://github.com/CoolProp/CoolProp/issues/468>`__ : Sanitize internal code in HAPropsSI
* `#467 <https://github.com/CoolProp/CoolProp/issues/467>`__ : Cp in HAPropsSI cannot be calculated in 5.0.7
* `#466 <https://github.com/CoolProp/CoolProp/issues/466>`__ : Prandtl number cannot be returned directly


5.0.7
-----

New Features:

* Added a Lua wrapper

Issues Closed:

* `#460 <https://github.com/CoolProp/CoolProp/issues/460>`__ : PropsSI ("Q", "P", valueP, "H", valueH, "REFPROP-R410A") only return 0
* `#459 <https://github.com/CoolProp/CoolProp/issues/459>`__ : PropsSI ("D", "P", valueP, "T", valueT, "R407C") return bad result in L+V Phasis
* `#456 <https://github.com/CoolProp/CoolProp/issues/456>`__ : Slave alert
* `#454 <https://github.com/CoolProp/CoolProp/issues/454>`__ : Add density dependency to entropy and enthalpy of incomprerssible fluids
* `#452 <https://github.com/CoolProp/CoolProp/issues/452>`__ : Allow mixtures to have zero mole fractions
* `#450 <https://github.com/CoolProp/CoolProp/issues/450>`__ : Calling PropsSI to get thermal conductivity throws an exception
* `#448 <https://github.com/CoolProp/CoolProp/issues/448>`__ : Retrieving acentric factor through Props1SI fails
* `#443 <https://github.com/CoolProp/CoolProp/issues/443>`__ : Javascript index.html is missing
* `#437 <https://github.com/CoolProp/CoolProp/issues/437>`__ : REFPROP predefined mixtures no longer work
* `#434 <https://github.com/CoolProp/CoolProp/issues/434>`__ : R404A Refprop value differs from Refprop Value in Excel
* `#432 <https://github.com/CoolProp/CoolProp/issues/432>`__ : All the mixture interaction parameters of Gernert are wrong
* `#431 <https://github.com/CoolProp/CoolProp/issues/431>`__ : REFPROP should not be reloaded after every call to PropsSI
* `#430 <https://github.com/CoolProp/CoolProp/issues/430>`__ : HAPropsSI is missing from the SWIG wrapper
* `#429 <https://github.com/CoolProp/CoolProp/issues/429>`__ : Entropy of Melinder fluids giving wrong results
* `#428 <https://github.com/CoolProp/CoolProp/issues/428>`__ : On windows, do not error out if REFPROP fluid files are not found in c:\Program Files\REFPROP
* `#427 <https://github.com/CoolProp/CoolProp/issues/427>`__ : HapropsSi("W","B", 279.15, "T", 293.15, "P", 101325) lead to a "-1.#IND" value
* `#425 <https://github.com/CoolProp/CoolProp/issues/425>`__ : Incompressible viscosity
* `#419 <https://github.com/CoolProp/CoolProp/issues/419>`__ : HapropSI ("T","B",273.15+37,"D",273.15+36.44,"P",101325) lead to an error ...
* `#416 <https://github.com/CoolProp/CoolProp/issues/416>`__ : Sphinx docs
* `#413 <https://github.com/CoolProp/CoolProp/issues/413>`__ : Incompressible entropy
* `#410 <https://github.com/CoolProp/CoolProp/issues/410>`__ : Phase envelope segfaults for pure fluids
* `#409 <https://github.com/CoolProp/CoolProp/issues/409>`__ : Trivial outputs
* `#408 <https://github.com/CoolProp/CoolProp/issues/408>`__ : HapropsSI function issues
* `#403 <https://github.com/CoolProp/CoolProp/issues/403>`__ : Error in new CoolProp version in the function HAPropsSI (variable combination 'PH' and 'W')
* `#401 <https://github.com/CoolProp/CoolProp/issues/401>`__ : Linux/OSX error with refprop 9.1* and mixtures containing  R1234YF
* `#400 <https://github.com/CoolProp/CoolProp/issues/400>`__ : HAPropsSI(Output, "B",valueB, "R", 1, "P", 101325) lead to an error
* `#398 <https://github.com/CoolProp/CoolProp/issues/398>`__ : HAPropsSI(Output, "B",252.84, "D";250.85, "P", 101325) lead to an infinite value
* `#387 <https://github.com/CoolProp/CoolProp/issues/387>`__ : Vectorised PropSI breaks plotting functions
* `#386 <https://github.com/CoolProp/CoolProp/issues/386>`__ : Bibtex numbering
* `#307 <https://github.com/CoolProp/CoolProp/issues/307>`__ : Transport Properties for Mixtures


5.0.6
-----

New Features:

* Mathematica wrapper finished

Issues Closed:

* `#396 <https://github.com/CoolProp/CoolProp/issues/396>`__ : Initialize fail for HEOS in mixture with Argon and CarbonDioxide (in Matlab)
* `#395 <https://github.com/CoolProp/CoolProp/issues/395>`__ : keyed_output and incompressibles
* `#394 <https://github.com/CoolProp/CoolProp/issues/394>`__ : Python list inputs
* `#391 <https://github.com/CoolProp/CoolProp/issues/391>`__ : release.bsh and source file
* `#390 <https://github.com/CoolProp/CoolProp/issues/390>`__ : Transport properties of water
* `#389 <https://github.com/CoolProp/CoolProp/issues/389>`__ : HAPropsSI("D", "T",273.15+20, "R", 0.8, "P", 101325) lead to an error
* `#384 <https://github.com/CoolProp/CoolProp/issues/384>`__ : Put the example.nb Mathematica file in the main folder
* `#383 <https://github.com/CoolProp/CoolProp/issues/383>`__ : When doing release, force a full build of the docs
* `#382 <https://github.com/CoolProp/CoolProp/issues/382>`__ : Fix up the mathematica docs
* `#379 <https://github.com/CoolProp/CoolProp/issues/379>`__ : After a release is done, delete the release folder
* `#378 <https://github.com/CoolProp/CoolProp/issues/378>`__ : Also integrate the sphinx docs into the binaries/release/unstable folder output
* `#377 <https://github.com/CoolProp/CoolProp/issues/377>`__ : Remove old mathematica files
* `#376 <https://github.com/CoolProp/CoolProp/issues/376>`__ : Add python to list of prerequisites for self-compilation in the docs
* `#329 <https://github.com/CoolProp/CoolProp/issues/329>`__ : Configure buildbot to send emails when we break things

5.0.5
-----

New Features:

* Added Mathematica wrapper
* Added ``Prandtl()`` function to ``AbstractState``
* Added vectorized ``PropsSImulti`` function that can return a matrix of outputs for vectors of state inputs and desired outputs

Removed Features:

* All the ``PropsSI`` overloads.  For all other types of inputs, the ``PropsSImulti`` function is now used

Issues Closed:

* `#375 <https://github.com/CoolProp/CoolProp/issues/375>`__ : If one input and one output to PropsSI, bubble error cleanly
* `#373 <https://github.com/CoolProp/CoolProp/issues/373>`__ : Move predefined mixture parsing to HelmholtzEOS initializer function
* `#372 <https://github.com/CoolProp/CoolProp/issues/372>`__ : Prandtl number is missing from AbstractState
* `#371 <https://github.com/CoolProp/CoolProp/issues/371>`__ : Parse inputs to PropsSI/PropsSI(vectorized) and turn into a vector of inputs
* `#370 <https://github.com/CoolProp/CoolProp/issues/370>`__ : Docs are missing all the fluid files
* `#368 <https://github.com/CoolProp/CoolProp/issues/368>`__ : CoolProp on iOS
* `#367 <https://github.com/CoolProp/CoolProp/issues/367>`__ : Python module architecture
* `#366 <https://github.com/CoolProp/CoolProp/issues/366>`__ : Get value of universal gas constant
* `#365 <https://github.com/CoolProp/CoolProp/issues/365>`__ : REFPROP_lib.h is missed in 5.0.4 source code zip
* `#364 <https://github.com/CoolProp/CoolProp/issues/364>`__ : Liquid and vapor saturation pressures are not the same for some fluids
* `#363 <https://github.com/CoolProp/CoolProp/issues/363>`__ : Revision synchronisation
* `#359 <https://github.com/CoolProp/CoolProp/issues/359>`__ : Add high-level function that allows for multiple outputs
* `#357 <https://github.com/CoolProp/CoolProp/issues/357>`__ : Vector functions and state class
* `#349 <https://github.com/CoolProp/CoolProp/issues/349>`__ : Host v4 docs

5.0.4
-----

BUGFIX: Lots of bugs squashed. 

New features: 

* Julia wrapper added
* Derivatives along the saturation line for pure fluids implemented
* Exposed the configuration getter/setter through SWIG (except for MATLAB)
* Added transport properties for xylenes and Ethylbenzene
* Surface tension for HFC pseudo-pures added

Issues Closed:

* `#355 <https://github.com/CoolProp/CoolProp/issues/355>`__ : In MSVC, too many symbols are exported in SWIG+MATLAB
* `#354 <https://github.com/CoolProp/CoolProp/issues/354>`__ : REFPROP headers
* `#353 <https://github.com/CoolProp/CoolProp/issues/353>`__ : Using HAPropsSI within circular reference on Mac Excel 2011 causes div/0 error!
* `#350 <https://github.com/CoolProp/CoolProp/issues/350>`__ : Python module docs
* `#347 <https://github.com/CoolProp/CoolProp/issues/347>`__ : Implement calc_melting_line for incompressibles
* `#346 <https://github.com/CoolProp/CoolProp/issues/346>`__ : Memory sanitizer is reporting errors with RPVersion function call
* `#344 <https://github.com/CoolProp/CoolProp/issues/344>`__ : skip typeerror in Excel to make 32-bit xlam work in 64-bit excel
* `#342 <https://github.com/CoolProp/CoolProp/issues/342>`__ : Refprop mixture with 4 components error
* `#339 <https://github.com/CoolProp/CoolProp/issues/339>`__ : Some SWIG tests fail due to the inclusion of rapidjson header
* `#337 <https://github.com/CoolProp/CoolProp/issues/337>`__ : ECS not yielding the proper values for eta and lambda
* `#332 <https://github.com/CoolProp/CoolProp/issues/332>`__ : Make the REFPROP wrapper code 1% more sane
* `#331 <https://github.com/CoolProp/CoolProp/issues/331>`__ : Excel wapper shouts errors (in Excel 2013)
* `#330 <https://github.com/CoolProp/CoolProp/issues/330>`__ : Implement ECS model for viscosity of xylenes and ethylbenzene
* `#326 <https://github.com/CoolProp/CoolProp/issues/326>`__ : expose configuration through SWIG
* `#325 <https://github.com/CoolProp/CoolProp/issues/325>`__ : Implement the generalized derivatives for REFPROP as well
* `#324 <https://github.com/CoolProp/CoolProp/issues/324>`__ : SetPath for Refprop
* `#322 <https://github.com/CoolProp/CoolProp/issues/322>`__ : Add method to AbstractState to return mixture component names
* `#321 <https://github.com/CoolProp/CoolProp/issues/321>`__ : Add more R-number aliases
* `#320 <https://github.com/CoolProp/CoolProp/issues/320>`__ : HAPropsSI("T", "V", 0.83, "R", 1, "P", 101325) & lead to infinite value
* `#319 <https://github.com/CoolProp/CoolProp/issues/319>`__ : Error in entropy calculation with TH inputs
* `#314 <https://github.com/CoolProp/CoolProp/issues/314>`__ : Add surface tension reference information to docs
* `#312 <https://github.com/CoolProp/CoolProp/issues/312>`__ : Small examples of the use of derivatives should be in docs
* `#309 <https://github.com/CoolProp/CoolProp/issues/309>`__ : MEG properties
* `#308 <https://github.com/CoolProp/CoolProp/issues/308>`__ : Set maximum states for saturation curves for pseudo-pures properly
* `#306 <https://github.com/CoolProp/CoolProp/issues/306>`__ : Surface Tension for HFC Pseudo-Pure is missing
* `#304 <https://github.com/CoolProp/CoolProp/issues/304>`__ : Develop some docs about hooking up with Julia code
* `#294 <https://github.com/CoolProp/CoolProp/issues/294>`__ : Add the clang sanitize tests to buildbot
* `#247 <https://github.com/CoolProp/CoolProp/issues/247>`__ : Implement thermal conductivity for o-Xylene, m-Xylene, p-Xylene, and Ethylbenzene
* `#238 <https://github.com/CoolProp/CoolProp/issues/238>`__ : add a function to retrieve derivatives along the saturation curve


5.0.3
-----
Bugfix, with some new functionality

The most important fix is for users of Microsoft Excel on windows. It is imperative to download a new CoolProp.dll, there was a serious bug in how Excel and CoolProp interact that has been fixed.

Issues Closed:

* `#293 <https://github.com/CoolProp/CoolProp/issues/293>`__ : Requirement for zipped source code file
* `#292 <https://github.com/CoolProp/CoolProp/issues/292>`__ : Update CycloHexane EOS
* `#289 <https://github.com/CoolProp/CoolProp/issues/289>`__ : Two-phase states don't work for DY flash
* `#288 <https://github.com/CoolProp/CoolProp/issues/288>`__ : Some calls in Excel throw FPU exceptions which throw error messages
* `#287 <https://github.com/CoolProp/CoolProp/issues/287>`__ : Predefined mixtures cannot be used in PropsSI
* `#285 <https://github.com/CoolProp/CoolProp/issues/285>`__ : Cannot solve for conductivity and viscosity
* `#284 <https://github.com/CoolProp/CoolProp/issues/284>`__ : Create build steps on the master that allow us to automate the releasing even more
* `#283 <https://github.com/CoolProp/CoolProp/issues/283>`__ : Change fullclean logic to use git pull to wipe the folder completely
* `#282 <https://github.com/CoolProp/CoolProp/issues/282>`__ : SWIG wrappers not converting errors in PropsSI to exceptions
* `#280 <https://github.com/CoolProp/CoolProp/issues/280>`__ : Describe the predefined mixtures with examples on website

5.0.2
-----
Bugfix.

Issues Closed:

* `#281 <https://github.com/CoolProp/CoolProp/issues/281>`__ : Surface Tension Errors
* `#278 <https://github.com/CoolProp/CoolProp/issues/278>`__ : Add script to generate milestone text automatically
* `#277 <https://github.com/CoolProp/CoolProp/issues/277>`__ : Fix doxygen docs for generalized residual helmholtz term
* `#275 <https://github.com/CoolProp/CoolProp/issues/275>`__ : Logscale densities for consistency plots
* `#274 <https://github.com/CoolProp/CoolProp/issues/274>`__ : P and D as inputs produces some errors
* `#273 <https://github.com/CoolProp/CoolProp/issues/273>`__ : hmolar, smolar etc. are incorrect for HEOS backend with PD inputs
* `#272 <https://github.com/CoolProp/CoolProp/issues/272>`__ : 32bit Pre-compiled Binary for C#
* `#254 <https://github.com/CoolProp/CoolProp/issues/254>`__ : Error : hapropsSI("R";"T";253;"B";252;"P";101325) lead to an error

5.0.1
-----
The first release with the automated release script. No major code changes.

5.0.0
-----
**MAJOR** The new version of CoolProp implementing the new structure based on AbstractState
**MAJOR** Some features have been temporarily (or permanently) deprecated
**MAJOR** CoolProp now supports mixtures
**MAJOR** Buildbot system powered by CMake set up to run builds after every commit
