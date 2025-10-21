# Testing Guide for Magnetic Force Implementations

## Quick Comparison Test

To verify that both implementations (original and refactored) produce identical results:

### Step 1: Run with Original Implementation

```bash
cd build

# Make sure USE_REFACTORED_MAGNETIC_FORCES = 0 in Constants.h
grep "USE_REFACTORED_MAGNETIC_FORCES" ../Constants.h

# Build and run
make
./AtomSimulation 1 > /tmp/original_run.log 2>&1
```

Save the first few log files:
```bash
cp logs/physics-*.log /tmp/original_physics.log
cp logs/physics-*-detailed.log /tmp/original_detailed.log
```

### Step 2: Run with Refactored Implementation

Edit `Constants.h` to enable refactored version:
```cpp
#define USE_REFACTORED_MAGNETIC_FORCES 1
```

Then rebuild and run:
```bash
make
./AtomSimulation 1 > /tmp/refactored_run.log 2>&1
```

Save the refactored log files:
```bash
cp logs/physics-*.log /tmp/refactored_physics.log
cp logs/physics-*-detailed.log /tmp/refactored_detailed.log
```

### Step 3: Compare Results

Compare the force magnitudes and particle trajectories:
```bash
# Compare the main physics logs
diff /tmp/original_physics.log /tmp/refactored_physics.log

# The only differences should be the "REFACTORED" prefix in log messages
# All numerical values should be identical
```

## Detailed Force Analysis

To understand which forces dominate in your simulation:

### Enable All Logging

Press these keys during simulation:
- `Ctrl+Shift+f` - Enable force detail logging
- `Ctrl+Shift+c` - Enable Coulomb detail logging
- `Ctrl+Shift+e` - Enable energy detail logging
- `l` - Enable dynamic logging
- `f` - Show force arrows visually

### Read the Logs

In the detailed log file, look for entries like:

```
REFACTORED mag-detail pair E0↔P0
  Distance: 1.23e-10
  μ₁: 9.27e-24 ⮕(0.00, 1.00, 0.00)
  μ₂: 5.05e-27 ⮕(0.00, 1.00, 0.00)
  [1] Dipole↔Dipole force on p2: 2.45e-18 ⮕(...)
  [2] Dipole-p2 ← Moving-charge-p1: 3.12e-19 ⮕(...)
  [2] Dipole-p1 ← Moving-charge-p2: 1.87e-21 ⮕(...)
  [3,4] B-field at p2 (dipole): 4.56e-05 ⮕(...)
  [3,4] B-field at p2 (Biot-Savart): 2.34e-08 ⮕(...)
  [3,4] B-field at p2 (total): 4.56e-05 ⮕(...)
```

This shows:
- **[1]** Dipole-dipole force magnitude
- **[2]** Force on dipoles from moving charges
- **[3,4]** B-field components (used for Lorentz force)

## Force Scaling Analysis

The different forces scale differently with distance:

| Force Type | Scaling | Typical magnitude |
|------------|---------|-------------------|
| Coulomb (electric) | 1/r² | Dominant at all distances |
| Dipole-dipole | 1/r⁴ | Important at r < 10⁻¹⁰ m |
| Dipole-moving charge | 1/r³ | Intermediate |
| Lorentz (charge-charge) | 1/r² × v | Small for low velocities |

At very small separations (< Bohr radius ≈ 5×10⁻¹¹ m), magnetic dipole forces can become comparable to electric forces.

## Common Issues and Solutions

### Issue: Dipole force seems too large

**Possible causes:**
1. Check `base_magnet` values in CreateParticles.cpp
   - Electrons use `BOHR_MAGNETON = 9.274e-24 J/T`
   - Protons use `NUCLEAR_MAGNETON = 5.051e-27 J/T`

2. Check if particles are very close (< 10⁻¹¹ m)
   - Dipole force scales as 1/r⁴, so it grows rapidly as r → 0
   - Force softening `FORCE_SOFTENING_FACTOR_SQ = 1e-26` prevents blow-up

3. Check magnetic moment alignment
   - If dipoles are anti-aligned along the separation vector, forces are maximized
   - Press `m` key to flip a dipole and observe changes

### Issue: Results differ between implementations

**This indicates a bug!** Both implementations should produce identical results. Check:
1. Compiler optimization settings
2. Numerical precision issues
3. Report the discrepancy with log files

### Issue: Energy is not conserved

This is expected because:
1. Energy clamping is applied when electrons exceed `CLAMP_TOTAL_ENERGY`
2. Time-stepping integration has numerical errors
3. The simulation uses a fixed timestep (not symplectic integration)

## Performance Notes

Both implementations have identical computational complexity:
- O(N²) for pair interactions
- O(N) for energy/position updates

The refactored version may be slightly slower due to more variable assignments, but this is negligible compared to the force calculations.

## Keyboard Controls Reference

During simulation:
- `?` - Print help
- `Up/+`, `Down/-` - Adjust timestep
- `p` - Redirect furthest particle to origin
- `z` - Zero velocity of furthest particle
- `m` - Flip magnetic dipole under cursor
- `f` - Toggle force arrows
- `l` - Toggle dynamic logging
- `[`, `]` - Adjust log interval
- `Ctrl+Shift+f` - Toggle force detail logging
- `Ctrl+Shift+c` - Toggle Coulomb detail logging
- `Ctrl+Shift+e` - Toggle energy detail logging

## Next Steps

After verifying both implementations work:

1. **Production use:** Set `USE_REFACTORED_MAGNETIC_FORCES = 0` (original is more compact)
2. **Debugging:** Set `USE_REFACTORED_MAGNETIC_FORCES = 1` (clearer logging)
3. **Physics investigation:** Use detailed logs to understand force balances
4. **Parameter tuning:** Adjust magnetic moments, timestep, etc. based on findings
