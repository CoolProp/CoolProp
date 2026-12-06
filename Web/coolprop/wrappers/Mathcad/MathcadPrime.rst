.. _mathcadprime:

********************************************************
CoolProp Wrapper for Mathcad Prime 7.0 or later (64-bit)
********************************************************

| Copyright Scott Polak and Ian Bell, 2013
| Updated by Jeff Henning, 2016

.. contents:: :depth: 1
   :local:

Pre-compiled binaries
=====================

Pre-compiled release binaries can be downloaded from :sfdownloads:`MathcadPrime`.  The latest development binaries coming from the nightly builds can be found at :sfnightly:`MathcadPrime`.

Installation and Verification
-----------------------------

* Copy ``CoolPropMathcadWrapper.dll`` file to ``C:\Program Files\PTC\Mathcad Prime x.0.0.0\Custom Functions``; where x.0.0.0 is the Mathcad Prime version being used (*7 or later*).

* Open the ``CoolPropFluidProperties.mcdx`` file in Mathcad Prime. Press ``<Ctrl>-F5`` to force recalculation of the entire workbook.  This file is in Mathcad Prime 7.0 format.

* (Optional) Use the Custom Functions add-in at `CustFunc <https://github.com/henningjp/CustFunc>`_ to provide a Custom Function pop-up (by pressing `<F3>`) that gives descriptions of each available function and its inputs and allows easy insertion of the CoolProp functions into the worksheet.

User-compiled binaries
======================

Common Requirements
-------------------

* Compilation of the Mathcad Prime wrapper requires a few :ref:`common wrapper pre-requisites <wrapper_common_prereqs>`

* You will need to have Visual Studio 2015 or later installed.  You will need the professional or community version of Visual Studio C++, or at least Visual Studio Express 2015 or later, as Mathcad Prime libraries are 64-bit and require the 64-bit compiler.

To Build
--------

* Recursively clone the CoolProp library to a local repository.::

    git clone https://github.com/CoolProp/CoolProp

* Change directory (cd) to the CoolProp directory you just created::

    cd CoolProp

* Go to the top level CoolProp directory and make a build directory (something like \buildprime)::

    mkdir buildprime
    cd buildprime

* Build the makefile using CMake (adjust root string for correct version of Prime)::

    cmake .. -DCOOLPROP_PRIME_MODULE=ON
             -DCOOLPROP_PRIME_ROOT="C:/Program Files/PTC/Mathcad Prime 10.0.0.0"
             -G "Visual Studio 17 2022" -A x64
             -DCMAKE_VERBOSE_MAKEFILE=ON

.. note::
   Mathcad Version: Use your version of Mathcad Prime in place of **"10.0.0.0"** (with `7.0.0.0` or later)

.. note::
   Compiler Bitness: Mathcad Prime is 64-bit, so the ``-A x64`` option is necessary in the Visual Studio string for VS2017 or later.

.. note::
   Older Compilers: Visual Studio versions earlier than 2017 will specify compiler bitness using the format **-G "Visual Studio 14 2015 Win64"** for the compiler string and will not use the ``-A`` option.

* Make the dynamic library (DLL)::

    cmake --build . --config Release

To Install and Use
------------------

* Copy ``CoolProp\\buildprime\\Release\\CoolPropMathcadWrapper.dll`` file to ```C:\\Program Files\\PTC\\Mathcad Prime 10.0.0.0\\Custom Functions`` (or your current version)

* Open the ``CoolPropFluidProperties.mcdx`` file in Mathcad Prime and Press **<Ctrl>-F5** to force recalculation of the entire workbook, all CoolProp functions should evaluate properly.

* **(Optional)** Use the Custom Functions add-in at `CustFunc <https://github.com/henningjp/CustFunc>`_  to provide a Custom Function pop-up (by pressing **<F3>**) that gives descriptions of each available function and its inputs and allows easy insertion of the CoolProp functions into the worksheet.

Alternative Direct IF97 Add-in
==============================

For users who only need fast water/steam properties, a second add-in that calls the IAPWS-IF97 formulation directly (without the rest of CoolProp in the loop) is shipped in the ``IF97-only`` sub-folder of the :sfdownloads:`MathcadPrime` folder and of the nightly builds folder at :sfnightly:`MathcadPrime`.  It is only included in releases after 8.1.0.  It is built from the `CoolProp/IF97 <https://github.com/CoolProp/IF97>`_ repository that provides CoolProp with the IF97 backend, and all of its functions begin with ``if97_`` so they do not conflict with the CoolProp add-in.  Like the CoolProp add-in, it uses SI units (pressure in Pa and energy in J).

The ``IF97-only`` sub-folder holds,

* ``IF97-SI.dll``,
* the matching unit wrappers include worksheet ``if97_Units_SI.mcdx``,
* an example worksheet ``if97_Usage_SI.mcdx``,
* a function help file ``if97_SI_EN.xml`` for the `CustFunc <https://github.com/henningjp/CustFunc>`_ add-in,
* and a README with the installation / usage details.

Follow the installation instructions in the README file and restart Mathcad Prime.  

.. attention::
  The add-in DLL works with Mathcad Prime 7.0 or later, but the support worksheets (``if97_Units_SI.mcdx`` and ``if97_Usage_SI.mcdx``) are saved in Mathcad Prime 10 format and require Prime 10 or later.

Speed
-----

The direct add-in is the fastest way to get IF97 properties of Water/Steam into Mathcad without the overhead of the full CoolProp wrapper / interface.  The table below shows the time for one sweep of 1,000 temperatures from 273.16 K to 2000 K at 10 MPa, evaluating enthalpy, entropy, density, and speed of sound at each point (4,000 values).  Times are the median of five full recalculations in Mathcad Prime 12.  The low-level calls create the state once, then use ``AS_update`` once per point and ``AS_get`` for each property.

.. list-table::
    :header-rows: 1
    :widths: 60 20 20

    * - Route
      - ms per sweep
      - vs. direct add-in
    * - Low-level ``SVDSBTL&IF97``
      - 1.6
      - 0.94x
    * - Direct IF97 add-in
      - 1.7
      - 1.0x
    * - Low-level ``IF97::Water``
      - 2.3
      - 1.4x
    * - Low-level ``HEOS``
      - 7.4
      - 4.4x
    * - ``PropsSI`` with ``IF97::Water``
      - 11.9
      - 7.0x
    * - ``PropsSI`` with ``HEOS``
      - 220
      - 129x
    * - ``PropsSI`` with ``SVDSBTL&IF97`` (estimated from 100 points)
      - about 4,150
      - about 2,400x

The ``SVDSBTL&IF97`` backend is only available in ``PropsSI`` when the configuration key ``ALLOW_SVDSBTL_IN_PROPSSI`` is set to true.  Each ``PropsSI`` call rebuilds the backend, which is why it is slower here; use the low-level calls to get the benefit of the interpolation tables.  The SVDSBTL backend does not provide specific heats, so these were left out of the comparison test.

.. raw:: html

    <div style="width: 100%; height: 2px; background-color: #72727254; margin-top: 2rem; margin-bottom: 0px; display: block; clear: both;"></div>
    <p style="margin-top: 4px; margin-bottom: 2rem; font-style: italic;">
        Page Last Updated and verified: 12-06-2026
    </p>
