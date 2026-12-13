
*******************
Welcome to CoolProp
*******************

These pages help you to get started using CoolProp and provide detailed information for the
returning user. Please feel free to browse the pages and use the menu on the left to navigate
on this website.

What is CoolProp?
-----------------

CoolProp is a C++ library that implements:

* :ref:`Pure and pseudo-pure fluid equations of state and transport properties <list_of_fluids>` for |num_pure_fluids| components
* :ref:`Mixture properties using high-accuracy Helmholtz energy formulations <mixtures>`
* :ref:`Correlations of properties of incompressible fluids and brines <Pure>`
* Computationally efficient tabular interpolation with :ref:`SVD+SBTL <SVDSBTL>` or :ref:`bicubic/TTSE <tabular_interpolation>`
* :ref:`Highest accuracy psychrometric routines <Humid-Air>`
* :ref:`User-friendly interface around the full capabilities of NIST REFPROP <REFPROP>`
* :ref:`Fast IAPWS-IF97 (Industrial Formulation) for Water/Steam <IF97>`
* :ref:`Cubic equations of state (SRK, PR) <cubic_backend>`
* :ref:`PC-SAFT equation of state <pcsaft_backend>`
* :ref:`Strict GERG-2004 / GERG-2008 equations of state for natural gases <gerg_backend>`

Environments Supported
----------------------

Programming Languages:

* Fully-featured wrappers: :ref:`Python (2.x, 3.x) <Python>`, :ref:`C++ (as static library) <static_library>`, :ref:`C++ as shared library <shared_library>`, `Modelica <https://github.com/modelica-3rdparty/ExternalMedia>`_, :ref:`Octave <Octave>`, :ref:`C# <Csharp>`, :ref:`VB.net <VBdotNet>`, :ref:`MathCAD <MathCAD>`, :ref:`Java <Java>`, :ref:`Android <Android>`, :ref:`MATLAB <MATLAB>`
* High-level interface only: :ref:`Labview <Labview>`, :ref:`EES <EES>`, :ref:`Microsoft Excel <Excel>`, :ref:`LibreOffice <LibreOffice>`, :ref:`Javascript <Javascript>`, :ref:`PHP <PHP>`, :ref:`FORTRAN <FORTRAN>`, :ref:`Maple <Maple>`, :ref:`Mathematica <Mathematica>`, :ref:`Scilab <Scilab>`, :ref:`Delphi & Lazarus <Delphi>`, :ref:`Julia <Julia>`

Architectures:

* 32-bit/64-bit
* Windows, Linux, OSX, Raspberry PI, VxWorks Compact Rio, etc. (if you can compile C++ on it, CoolProp will run)


High-Level Interface Example
----------------------------

In most languages, the code to calculate density ``D`` of Nitrogen at a temperature ``T`` of 298 K and a pressure ``P`` of 101325 Pa is something like::

    rho = PropsSI('D', 'T', 298.15, 'P', 101325, 'Nitrogen')

See more examples of PropsSI usage at :ref:`High-Level interface <high_level_api>` or :ref:`Examples <examples>`

.. _help:

Help
----

* (**General Discussion**) Create a new discussion at `Github CoolProp Discussions <https://github.com/CoolProp/CoolProp/discussions>`_
* (**Bugs, feature requests**) File a `Github issue <https://github.com/CoolProp/CoolProp/issues>`_
* (**Support the project**) :ref:`Sponsor CoolProp <sponsor>`

Projects Using CoolProp
-----------------------------------

* `Thermocycle <https://github.com/thermocycle/thermocycle-library>`_ - open-source library for dynamic modelling of thermal systems
* `PDSim <https://pdsim.sourceforge.net/>`_ - quasi-steady simulation of positive displacement compressors and expanders
* `ACHP <https://achp.sourceforge.net/>`_ - modelling direct expansion and secondary loops for residential-scale systems
* `DWSim <https://dwsim.org>`_ - chemical process simulator
* `fProperties <https://fproperties.jfcoronel.org/>`_ - fluid properties calculator
* `Web Thermodynamics Example using CoolProp <https://github.com/dvd101x/web-thermodynamics>`_ -  web calculator using mathjs
* `pSolver <https://psolver.jfcoronel.org/>`_ - analyze, solve and edit problems on a graphical sheet
* `HydDown <https://andr1976.github.io/HydDown/>`_ - calculating hydrogen pressure vessel filling and discharge
* `HYRAM+ <https://energy.sandia.gov/programs/sustainable-transportation/hydrogen/hydrogen-safety-codes-and-standards/hyram/>`_ - hydrogen and other alternative fuels risk assessment models
* `UH2SC <https://github.com/sandialabs/uh2sc>`_ - underground hydrogen salt cavern simulation tool
* `Calcumber <https://calcumber.app/fluid-properties/>`_ - notebook-style unit-aware web calculator
* `FluidProps <https://fluidprops.com>`_ - free fluid property calculators and steam tables built on CoolProp
* `Thermoprops <https://luisbedoia.github.io/thermoprops/>`_ - web calculator for fluid states and p-h, T-s and other thermodynamic diagrams
* `TESPy <https://tespy.readthedocs.io/en/main/>`_ - thermodynamic process simulator for heat pumps, ORCs etc.
* `HP Calculation tools <https://oleksandrhlushchenko-spec.github.io/hp-calculation-tools/>`_ - browser calculators for transcritical CO2 refrigeration plants, high-temperature heat pump cycles (pure fluids and mixtures) and heat exchangers
* `thermo-props.com <https://thermo-props.com/fluids/>`_ - free browser calculators and interactive p-T, p-h, T-s and h-s diagrams for 21 fluids, with equations of state exported from CoolProp

Main Developers
---------------

.. warning:: Please do not email the developers directly, see :ref:`Help` above for assistance (this way the correspondence is google-able)

The primary developers are:

- `Ian Bell <mailto:ian.h.bell@gmail.com>`_, Bell Thermal Consultants
- `Jorrit Wronski <mailto:jow@cleanheatpartners.com>`_, `Clean Heat Partners <https://www.cleanheatpartners.com>`_, Denmark
- `Sylvain Quoilin <mailto:squoilin@ulg.ac.be>`_, `Vincent Lemort <mailto:vincent.lemort@ulg.ac.be>`_, Thermodynamics Laboratory, University of Liege, Liege, Belgium

Please be so kind and cite our work in your publication: :ref:`Citation information <citation>`.

Supporters
----------

\

.. image:: _static/logo_labothap.png
   :height: 100px
   :alt: labothap
   :target: https://www.labothap.uliege.be/cms/c_6307260/en/thermodynamics-laboratory

.. image:: _static/logo_ORCNext.jpg
   :height: 100px
   :alt: ORCNext

\

.. image:: _static/logo_herrick.png
   :height: 100px
   :alt: Herrick
   :target: https://engineering.purdue.edu/Herrick

\

.. image:: _static/logo_dtu_mekanik.png
   :height: 50px
   :alt: DTU Mechanical Engineering - Section for Thermal Energy
   :target: https://construct.dtu.dk/Sections/thermal-energy


License Information
-------------------

CoolProp has flexible licensing terms and you can use it for commercial projects and academic work free of charge. Have a look at the actual `license <https://github.com/CoolProp/CoolProp/blob/master/LICENSE>`_, if you are in doubt.
