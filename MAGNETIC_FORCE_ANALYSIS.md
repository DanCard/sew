# Magnetic Force Calculation Analysis and Refactoring

## Analysis of Original Implementation

After careful examination of the original `calcPairForces()` and `calcEnergyForParticle()` functions in Physics.cpp, I found that **all four required magnetic interactions were actually present**, but they were organized in a way that made this non-obvious:

### Four Required Magnetic Interactions

Each particle has **two sources** of magnetic fields:
- **A)** Intrinsic magnetic dipole moment (μ = magnet_dir × magnet_strength)
- **B)** Magnetic field from moving charge (Biot-Savart law)

Therefore, between any two particles, there are **four** magnetic force interactions:

#### 1. DIPOLE ↔ DIPOLE Interaction
**Original code: Lines 454-488**
- Force between the two intrinsic magnetic moments
- Formula: F ∝ (3μ₀/4πr⁴) × [angular terms involving μ₁, μ₂, and r̂]
- **Status: ✅ PRESENT and CORRECT**

#### 2. DIPOLE ↔ MOVING CHARGE B-Field
**Original code: Lines 490-519**
- Force on each particle's dipole from the B-field created by the other particle's moving charge
- Formula: F = ∇(μ · B_moving_charge)
- **Status: ✅ PRESENT and CORRECT**

#### 3. MOVING CHARGE ↔ DIPOLE B-Field
**Original code: Lines 587-599 (B-field accumulation) + Line 704 (Lorentz force)**
- Lorentz force on moving charge from dipole-generated B-field: F = q(v × B_dipole)
- **Status: ✅ PRESENT and CORRECT**

#### 4. MOVING CHARGE ↔ MOVING CHARGE
**Original code: Lines 587-599 (Biot-Savart B-field) + Line 704 (Lorentz force)**
- Lorentz force on moving charge from B-field of other moving charges
- Formula: F = q(v × B_Biot-Savart)
- **Status: ✅ PRESENT and CORRECT**

## Why the Confusion?

The confusion arose because:

1. **Interactions 3 & 4 are split across two functions:**
   - B-field accumulation happens in `calcPairForces()` (lines 587-599)
   - The Lorentz force F = q(v × B) is applied in `calcEnergyForParticle()` (line 704)

2. **The B-field accumulation combines both sources:**
   - `B_total = B_dipole + B_Biot-Savart`
   - This is actually the correct physics! The Lorentz force depends on the **total** B-field

3. **Interaction 2 tracking:**
   - Forces on dipoles from moving charges are added to `p.moving_charge_force`
   - This naming suggests it's only about moving charges, but it's actually the force on the **dipole** from the moving charge's B-field

## The Refactored Implementation

I created new versions `calcPairForces_refactored()` and `calcEnergyForParticle_refactored()` that:

1. **Explicitly separate and label all four interactions** with clear comments
2. **Make the physics more obvious** by showing where each force comes from
3. **Provide detailed logging** that tags each force component with [1], [2], [3,4] labels
4. **Are mathematically identical** to the original implementation

## How to Use

### Toggle Between Implementations

In `Constants.h`, set the flag:

```cpp
// Set to 1 to use refactored version, 0 to use original
#define USE_REFACTORED_MAGNETIC_FORCES 0  // Currently using original
```

Change to `1` to use the refactored version.

### Build and Test

```bash
cd build
cmake ..
make
./AtomSimulation 1
```

### Compare Results

You can run both versions and compare the detailed logs to verify they produce identical results. The refactored version prefixes log lines with "REFACTORED" for easy identification.

## Key Insights

### The Original Implementation is Correct

The original code correctly implements all four magnetic interactions. The physics is sound.

### Potential Areas for Investigation

If you're seeing unexpected dipole forces, consider investigating:

1. **Magnitude of magnetic moments** (magnet_strength values)
   - Check `p.base_magnet` initialization in CreateParticles.cpp
   - Verify the sinusoidal modulation: `magnet_strength = base_magnet * (1 + cos(phase))`

2. **Dipole direction evolution**
   - Whether dipoles are aligned with local B-field
   - The smoothing parameter `MAGNET_DIR_SMOOTH_ALPHA = 0.15`

3. **Relative scaling between forces**
   - Coulomb force: F ∝ 1/r²
   - Dipole-dipole: F ∝ 1/r⁴
   - Dipole-moving charge: F ∝ 1/r³
   - At very small distances, dipole forces can dominate

4. **Force softening**
   - `FORCE_SOFTENING_FACTOR_SQ = 1e-26`
   - This affects all force calculations near r → 0

## Mathematical Formulas Reference

### Magnetic Dipole-Dipole Force
```
F = (3μ₀/4πr⁴) × [μ₂(μ₁·r̂) + μ₁(μ₂·r̂) + r̂(μ₁·μ₂) - 5r̂(μ₁·r̂)(μ₂·r̂)]
```

### Force on Dipole from Moving Charge B-field
```
B_moving_charge = (μ₀/4π) × (q/r²) × (v × r̂)
F_on_dipole = ∇(μ · B) = (μ₀/4π) × (q/r³) × [3(μ × v)·r̂ r̂ - (μ × v)]
```

### Dipole B-field
```
B_dipole = (μ₀/4πr³) × [3(μ·r̂)r̂ - μ]
```

### Lorentz Force
```
F_Lorentz = q(v × B_total)
where B_total = Σ(B_dipole_i + B_moving_charge_i) for all other particles
```

## Recommendations

1. **Use the refactored version for clarity** when debugging or understanding the physics
2. **Use the original version for production** (it's slightly more compact)
3. **Enable detailed magnetic logging** with Ctrl+Shift+m to see force breakdowns
4. **Compare force magnitudes** to understand which interactions dominate in your simulation

## Files Modified

- `Constants.h`: Added `USE_REFACTORED_MAGNETIC_FORCES` flag
- `Physics.cpp`: Added refactored functions with comprehensive documentation
- `Physics.cpp`: Updated `physics_calc_thread()` to use flag-controlled dispatch
