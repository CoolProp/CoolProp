"""Record results from the CoolProp shared library, without Wolfram.

Usage: python Reference.py <library> <out.json>

The paclet's tests compare against these results. They are made on each
computer from the library being tested, so the JSON file is not committed.
"""

import ctypes
import json
import math
import sys
from ctypes import POINTER, byref, c_char_p, c_double, c_int, c_long, create_string_buffer

R32_R125 = "HEOS::R32[0.697615]&R125[0.302385]"

PROPS_SI = {
    "water-D": ("D", "T", 300, "P", 101325, "Water"),
    "water-H-from-PQ": ("Hmass", "P", 101325, "Q", 1, "Water"),
    "water-T-from-PH": ("T", "P", 101325, "H", 1.0e5, "Water"),
    "water-viscosity": ("V", "T", 300, "P", 101325, "Water"),
    "water-dHdT": ("d(Hmass)/d(T)|P", "T", 300, "P", 101325, "Water"),
    "water-d2HdT2": ("d(d(Hmass)/d(T)|P)/d(T)|P", "T", 300, "P", 101325, "Water"),
    "mixture-D": ("D", "T", 300, "P", 101325, R32_R125),
    "r410a-D": ("D", "T", 300, "P", 101325, "R410A.mix"),
    "meg-D": ("D", "T", 300, "P", 101325, "INCOMP::MEG-20%"),
    "mixture-viscosity": ("V", "T", 300, "P", 101325, R32_R125),
    "bad-temperature": ("D", "T", -5, "P", 101325, "Water"),
    "bad-fluid": ("D", "T", 300, "P", 101325, "NotAFluid"),
    "bad-output": ("NotAnOutput", "T", 300, "P", 101325, "Water"),
}
# Second points, so that lists of two can be compared with single calls
PROPS_SI.update({name + "-310K": (a[0], a[1], 310, *a[3:]) for name, a in list(PROPS_SI.items()) if a[1] == "T" and a[2] == 300 and not name.startswith("bad")})

PROPS1_SI = {
    "water-Tcrit": ("Water", "Tcrit"),
    "water-molemass": ("Water", "M"),
    "co2-ptriple": ("CO2", "ptriple"),
    "bad-fluid": ("NotAFluid", "Tcrit"),
    "bad-output": ("Water", "NotAnOutput"),
}

HAPROPS_SI = {
    "W": ("W", "T", 298.15, "P", 101325, "R", 0.5),
    "Hda": ("Hda", "T", 298.15, "P", 101325, "R", 0.5),
    "Hha": ("Hha", "T", 298.15, "P", 101325, "R", 0.5),
    "Twb": ("Twb", "T", 298.15, "P", 101325, "R", 0.5),
    "Tdp": ("Tdp", "T", 298.15, "P", 101325, "W", 0.01),
    "bad-humidity": ("W", "T", 298.15, "P", 101325, "R", 2.5),
    "bad-output": ("NotAnOutput", "T", 298.15, "P", 101325, "R", 0.5),
}

PHASE_SI = {
    "liquid": ("T", 300, "P", 101325, "Water"),
    "gas": ("T", 400, "P", 101325, "Water"),
    "twophase": ("P", 101325, "Q", 0.5, "Water"),
    "supercritical": ("T", 700, "P", 3.0e7, "Water"),
    "bad-temperature": ("T", -5, "P", 101325, "Water"),
    "bad-fluid": ("T", 300, "P", 101325, "NotAFluid"),
}

FLUID_PARAMS = {
    "water-CAS": ("Water", "CAS"),
    "water-formula": ("Water", "formula"),
    "co2-aliases": ("CO2", "aliases"),
    "bad-fluid": ("NotAFluid", "CAS"),
    "bad-param": ("Water", "NotAParameter"),
}

GLOBAL_PARAMS = ("version", "gitrevision", "parameter_list", "fluids_list", "NotAParameter")


def load(path):
    lib = ctypes.CDLL(path)
    s, d, i, n = c_char_p, c_double, c_int, c_long
    status = [POINTER(n), s, n]
    for name, result, args in (
        ("PropsSI", d, [s, s, d, s, d, s]),
        ("Props1SI", d, [s, s]),
        ("HAPropsSI", d, [s, s, d, s, d, s, d]),
        ("PhaseSI", n, [s, d, s, d, s, s, i]),
        ("get_global_param_string", n, [s, s, i]),
        ("get_parameter_information_string", n, [s, s, i]),
        ("get_fluid_param_string", n, [s, s, s, i]),
        ("get_param_index", n, [s]),
        ("get_input_pair_index", n, [s]),
        ("AbstractState_factory", n, [s, s, *status]),
        ("AbstractState_free", None, [n, *status]),
        ("AbstractState_update", None, [n, n, d, d, *status]),
        ("AbstractState_keyed_output", d, [n, n, *status]),
    ):
        f = getattr(lib, name)
        f.restype, f.argtypes = result, args
    return lib


def text(value):
    return value.encode("utf-8")


def global_string(lib, name, size=200000):
    buffer = create_string_buffer(size)
    ok = lib.get_global_param_string(text(name), buffer, size)
    return ok, buffer.value.decode("utf-8", "replace")


def number_case(lib, function, args):
    encoded = [text(a) if isinstance(a, str) else float(a) for a in args]
    value = getattr(lib, function)(*encoded)
    if math.isfinite(value):
        return {"value": value}
    return {"error": global_string(lib, "errstring")[1]}


def phase_case(lib, args):
    buffer = create_string_buffer(2000)
    encoded = [text(a) if isinstance(a, str) else float(a) for a in args]
    ok = lib.PhaseSI(*encoded, buffer, len(buffer))
    result = buffer.value.decode("utf-8", "replace")
    # PhaseSI reports success even when it fails; the text says so instead
    if ok != 1 or result.startswith("unknown"):
        return {"error": result.partition(":")[2].strip() or global_string(lib, "errstring")[1]}
    return {"value": result}


def string_case(lib, ok, value):
    return {"value": value} if ok == 1 else {"error": global_string(lib, "errstring")[1]}


def information(lib, parameter, kind):
    buffer = create_string_buffer(text(kind), 2000)
    ok = lib.get_parameter_information_string(text(parameter), buffer, len(buffer))
    return string_case(lib, ok, buffer.value.decode("utf-8", "replace"))


def fluid_param(lib, args):
    buffer = create_string_buffer(20000)
    ok = lib.get_fluid_param_string(text(args[0]), text(args[1]), buffer, len(buffer))
    return string_case(lib, ok, buffer.value.decode("utf-8", "replace"))


def state_values(lib, backend, fluids, pair, value1, value2, outputs):
    code, message = c_long(0), create_string_buffer(1000)

    def call(name, *args):
        result = getattr(lib, name)(*args, byref(code), message, len(message))
        if code.value != 0:
            raise RuntimeError(f"{name}: {message.value.decode()}")
        return result

    handle = call("AbstractState_factory", text(backend), text(fluids))
    try:
        call("AbstractState_update", handle, lib.get_input_pair_index(text(pair)), value1, value2)
        return [call("AbstractState_keyed_output", handle, lib.get_param_index(text(o))) for o in outputs]
    finally:
        call("AbstractState_free", handle)


def main(library, out):
    lib = load(library)
    cases = []

    def add(name, function, args, result):
        warning = global_string(lib, "warnstring")[1]
        if warning:
            result["warning"] = warning
        global_string(lib, "errstring")
        cases.append({"id": f"{function}:{name}", "function": function, "args": list(args), **result})

    global_string(lib, "warnstring")
    global_string(lib, "errstring")
    for function, table in (("PropsSI", PROPS_SI), ("Props1SI", PROPS1_SI), ("HAPropsSI", HAPROPS_SI)):
        for name, args in table.items():
            add(name, function, args, number_case(lib, function, args))
    for name, args in PHASE_SI.items():
        add(name, "PhaseSI", args, phase_case(lib, args))
    for name in GLOBAL_PARAMS:
        add(name, "get_global_param_string", (name,), string_case(lib, *global_string(lib, name)))
    for name, args in FLUID_PARAMS.items():
        add(name, "get_fluid_param_string", args, fluid_param(lib, args))
    for parameter in global_string(lib, "parameter_list")[1].split(","):
        for kind in ("units", "long", "short", "IO"):
            add(f"{parameter}-{kind}", "get_parameter_information_string", (parameter, kind), information(lib, parameter, kind))
    state = ("HEOS", "Water", "PT_INPUTS", 101325.0, 300.0)
    outputs = ("Dmass", "Hmass", "Smass")
    for output, value in zip(outputs, state_values(lib, *state, outputs)):
        add(output, "AbstractState", (*state, output), {"value": value})

    # A good case that fails here would be saved as an expected error, and an empty text would match any message
    for case in cases:
        name = case["id"].partition(":")[2]
        if ("error" in case) != name.startswith(("bad-", "NotA")):
            sys.exit(f"FAILED: {case['id']} gave {case.get('error', case.get('value'))!r}")
        if "error" in case and not case["error"].strip():
            sys.exit(f"FAILED: {case['id']} has no error text")

    with open(out, "w", encoding="utf-8") as f:
        json.dump({"version": global_string(lib, "version")[1], "cases": cases}, f, indent=1, allow_nan=False)
    errors = sum("error" in c for c in cases)
    print(f"{len(cases)} cases ({errors} errors, {sum('warning' in c for c in cases)} with warnings) from CoolProp {global_string(lib, 'version')[1]}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
