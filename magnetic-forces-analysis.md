# Magnetic Force Calculation Analysis and Refactoring

### Four Required Magnetic Interactions

Each particle has **two sources** of magnetic fields:

- **A)** Intrinsic magnetic dipole moment (μ = magnet_dir × magnet_strength)
- **B)** Magnetic field from moving charge (Biot-Savart law)

Therefore, between any two particles, there are **four** magnetic force interactions:

#### 1. DIPOLE ↔ DIPOLE Interaction

- Force between the two intrinsic magnetic moments
- Formula: F ∝ (3μ₀/4πr⁴) × [angular terms involving μ₁, μ₂, and r̂]

#### 2. DIPOLE ↔ MOVING CHARGE B-Field

- Force on each particle's dipole from the B-field created by the other particle's moving charge
- Formula: F = ∇(μ · B_moving_charge)

#### 3. MOVING CHARGE ↔ DIPOLE B-Field

- Lorentz force on moving charge from dipole-generated B-field: F = q(v × B_dipole)

#### 4. MOVING CHARGE ↔ MOVING CHARGE

- Lorentz force on moving charge from B-field of other moving charges
- Formula: F = q(v × B_Biot-Savart)

## Key Insights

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
