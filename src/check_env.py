import importlib
import sys

packages = {
    "numpy": "numpy",
    "scipy": "scipy",
    "matplotlib": "matplotlib",
    "pandas": "pandas",
    "tellurium": "tellurium",
    "libsbml": "libsbml",
}

print("=== Package versions ===")
for display_name, import_name in packages.items():
    try:
        mod = importlib.import_module(import_name)
        version = getattr(mod, "__version__", "unknown")
        print(f"  {display_name}: {version}")
    except ImportError as e:
        print(f"  {display_name}: IMPORT ERROR -- {e}")
        sys.exit(1)

print()
print("=== Tellurium SBML simulation test ===")
import tellurium as te

antimony_model = """
model simple_reaction
    compartment C = 1.0;
    species A in C, B in C;
    A = 10.0;
    B = 0.0;
    k1 = 0.1;
    R1: A -> B; k1 * A;
end
"""

r = te.loadAntimonyModel(antimony_model)
result = r.simulate(0, 10, 10)
print(f"  Simulated {len(result)} time points")
print(f"  Time range: {result['time'][0]:.1f} -> {result['time'][-1]:.1f}")
print(f"  A(0)={result['[A]'][0]:.4f}, A(end)={result['[A]'][-1]:.4f}")
print(f"  B(0)={result['[B]'][0]:.4f}, B(end)={result['[B]'][-1]:.4f}")

print()
print("OK: okruzhenie gotovo")
