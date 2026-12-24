.. _GoogleSheets:

*************
Google Sheets
*************

CoolProp runs inside Google Sheets as custom functions, with no add-on, server or
installation. It is CoolProp compiled to WebAssembly and published as an Apps Script
library, so the results are CoolProp's own, for every fluid CoolProp has.

Getting started
===============

1. Open the template, **CoolProp for Google Sheets**, and make your own copy:
   https://docs.google.com/spreadsheets/d/1IsPxyhLLNkJm8NCWSy9ea6zKFWsE6GYV1_vOeF6Lnvs/copy
2. Use the functions in any cell of your copy, for example::

       =PROPSSI("H", "T", 300, "P", 101325, "Water")

To add CoolProp to an existing spreadsheet instead, open **Extensions > Apps Script** in
that spreadsheet, add a script file (**+** next to **Files**, then **Script**), named for
example ``CoolProp``, and paste in the contents of `sheet/Code.js
<https://github.com/CoolProp/CoolProp/blob/master/wrappers/GoogleSheets/sheet/Code.js>`_.
Leave ``Code.gs`` and any other files as they are. Then under **Libraries** add the script ID ``17H-iTlcUMryY7ImSfS1b2PxsV2xxoE5inkxsMop8NEvilJdWgFEMZ3tc`` with the identifier
``CoolProp`` and the newest version.

Functions
=========

All values are in SI units, as in :ref:`the high-level interface <high_level_api>`.

``PROPSSI(output, name1, value1, name2, value2, fluid)``
    :ref:`PropsSI <high_level_api>`. ``fluid`` may be a pure fluid (``"R134a"``), an
    alias or CAS number, a fluid with a backend (``"HEOS::Water"``), a mixture
    (``"R32[0.697615]&R125[0.302385]"``) or an incompressible (``"INCOMP::MEG[0.5]"``).
``PROPS1SI(output, fluid)``
    Properties that need no state, such as ``"Tcrit"``, ``"pcrit"`` or ``"molar_mass"``.
``HAPROPSSI(output, name1, value1, name2, value2, name3, value3)``
    :ref:`Humid air <Humid-Air>`.
``COOLPROP_FLUIDS()``
    Lists every available fluid.
``COOLPROP_VERSION()``
    The CoolProp version and source commit the spreadsheet is using.

Use ranges
==========

Every formula is a separate run in Google's servers, and each run starts CoolProp from
scratch, which takes two to four seconds. Evaluating the values themselves is fast, about
20 µs each. So give one formula a whole range rather than writing one formula per cell::

    =PROPSSI("H", "T", A2:A200, "P", 101325, "R1234yf")

computes 199 values in a single run. Either or both of ``value1`` and ``value2`` may be
ranges (two ranges must have the same shape), and blank cells give blank results.

For heavy calculations, use CoolProp on your own computer, for example from
:ref:`Python <Python>` or :ref:`Excel <Excel>`.

How it works
============

Only water and air are built into the library. The first time a formula uses another fluid,
the library downloads that fluid's data from the CoolProp repository on GitHub, at the
exact commit the library was built from, through the jsDelivr CDN, and keeps it in Google's
cache for six hours. Only the fluid's name goes into the request; nothing from your
spreadsheet is sent anywhere.

The spreadsheet's script pins a version of the library, so a spreadsheet keeps the same
CoolProp until its owner changes the version under **Extensions > Apps Script >
Libraries**. ``COOLPROP_VERSION()`` shows which one is in use.

Limitations
===========

* REFPROP is not available.
* Tabular backends (``BICUBIC&HEOS``, ``TTSE&HEOS``) build their tables on every run and
  are far slower than ``HEOS`` here.
* A single run is limited by Google to 30 seconds.
* Fluid names with options (``"R134a?{...}"``) and the ``-SRK`` / ``-PengRobinson``
  suffixes do not download fluid data; they work only for fluids already loaded in the
  same run, such as Water and Air.

Maintainers
===========

Building, testing and releasing the library are described in
`wrappers/GoogleSheets/README.md
<https://github.com/CoolProp/CoolProp/blob/master/wrappers/GoogleSheets/README.md>`_.
