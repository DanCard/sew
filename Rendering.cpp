#include "Rendering.h"

#include <vtkActor.h>
#include <vtkAxesActor.h>
#include <vtkBillboardTextActor3D.h>
#include <vtkCallbackCommand.h>
#include <vtkCamera.h>
#include <vtkCaptionActor2D.h>
#include <vtkCellArray.h>
#include <vtkInformation.h>
#include <vtkInformationIntegerKey.h>
#include <vtkInteractorStyleTrackballCamera.h>
#include <vtkLODActor.h>
#include <vtkMatrix4x4.h>
#include <vtkNamedColors.h>
#include <vtkObjectFactory.h>
#include <vtkPoints.h>
#include <vtkPolyData.h>
#include <vtkPolyDataMapper.h>
#include <vtkProp.h>
#include <vtkPropPicker.h>
#include <vtkProperty.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRenderer.h>
#include <vtkSphereSource.h>
#include <vtkTextActor.h>
#include <vtkTextProperty.h>
#include <vtkTimerLog.h>
#include <vtkTransform.h>
#include <vtkVertex.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <random>
#include <sstream>

#include "ActorFactory.h"
#include "Constants.h"
#include "Hud.h"
#include "Physics.h"
#include "RenderLoop.h"
#include "Tail.h"

// Actor creation and tagging moved to ActorFactory.*

// Tagging helpers moved to ActorFactory.*

// tail utilities moved to Tail.cpp

namespace {
constexpr double VISUAL_SCALE_FACTOR = 1e12;
constexpr double FORCE_LINE_VISUAL_SCALE = 0.15625;  // Half of 0.3125
constexpr double FORCE_LINE_MIN_VISIBLE_FORCE = 1e-8;
constexpr double FORCE_LINE_MIN_LENGTH = 0.0000625;  // Half of 0.000125
constexpr double FORCE_LINE_MAX_LENGTH = 0.078125;   // Half of 0.15625
constexpr double FORCE_LINE_THICKNESS = 0.009;       // Double of 0.0045
constexpr double FORCE_LINE_BASE_OFFSET = 0.004;
constexpr double MAG_FIELD_BASE_SCALE = 0.025;  // Half of 0.05
constexpr double MAG_FIELD_MIN_VIS_STRENGTH = 1e-6;
constexpr double MAG_FIELD_MIN_SCALE_FACTOR = 0.45;
constexpr double MAG_FIELD_MAX_SCALE_FACTOR = 0.95;
constexpr double MAG_FIELD_MIN_OPACITY = 0.55;
constexpr double MAG_FIELD_MAX_OPACITY = 0.95;
constexpr double PARTICLE_LABEL_VERTICAL_OFFSET = 0.01;
constexpr double PARTICLE_LABEL_BASE_SCALE = 0.0035;
constexpr auto PARTICLE_LABEL_INITIAL_FLASH_INTERVAL = std::chrono::milliseconds(500); // Base cadence
constexpr auto PARTICLE_LABEL_INTERVAL_INCREMENT = std::chrono::milliseconds(400);     // Increase interval after each flash
constexpr auto PARTICLE_LABEL_FLASH_DURATION = std::chrono::milliseconds(1500);        // Keep them on screen briefly
constexpr double PROXIMITY_CAMERA_ZOOM_RATIO = 0.25;
constexpr double PROXIMITY_CAMERA_DISTANCE_FACTOR = 4.0;
constexpr double PROXIMITY_CAMERA_MIN_DISTANCE = 0.01;
constexpr double PROXIMITY_CAMERA_SMOOTH_ALPHA = 0.18;
constexpr double PROXIMITY_CAMERA_TRIGGER_DIST = 2e-14;
constexpr double PROXIMITY_CAMERA_TRIGGER_DIST_SQ =
    PROXIMITY_CAMERA_TRIGGER_DIST * PROXIMITY_CAMERA_TRIGGER_DIST;

struct ParticleLabelState {
  bool initialized = false;
  std::chrono::steady_clock::time_point last_flash{};
  std::chrono::steady_clock::time_point visible_until{};
  std::chrono::steady_clock::duration interval = PARTICLE_LABEL_INITIAL_FLASH_INTERVAL;
};

ParticleLabelState &particleLabelState() {
  static ParticleLabelState state;
  return state;
}

bool updateParticleLabelVisibility() {
  auto now = std::chrono::steady_clock::now();
  auto &label_state = particleLabelState();
  if (!label_state.initialized) {
    label_state.initialized = true;
    label_state.interval = PARTICLE_LABEL_INITIAL_FLASH_INTERVAL;
    label_state.last_flash = now;
    label_state.visible_until = now + PARTICLE_LABEL_FLASH_DURATION;
    label_state.interval += PARTICLE_LABEL_INTERVAL_INCREMENT;
  } else if (now - label_state.last_flash >= label_state.interval) {
    label_state.last_flash = now;
    label_state.visible_until = now + PARTICLE_LABEL_FLASH_DURATION;
    label_state.interval += PARTICLE_LABEL_INTERVAL_INCREMENT;
  }
  return now <= label_state.visible_until;
}

Vec3 lerpVec3(const Vec3 &from, const Vec3 &to, double alpha) {
  alpha = std::clamp(alpha, 0.0, 1.0);
  return from * (1.0 - alpha) + to * alpha;
}

struct OrthonormalBasis {
  Vec3 x_axis;
  Vec3 y_axis;
  Vec3 z_axis;
};

OrthonormalBasis buildBasisFromDirection(Vec3 dir) {
  double dir_len = magnitude(dir);
  if (dir_len < 1e-6 || !std::isfinite(dir_len)) {
    dir = {0.0, 1.0, 0.0};
    dir_len = 1.0;
  }
  Vec3 z_axis = dir / dir_len;
  Vec3 ref = {0.0, 1.0, 0.0};
  if (std::abs(dot(z_axis, ref)) > 0.98) {
    ref = {1.0, 0.0, 0.0};
  }
  Vec3 x_axis = cross(ref, z_axis);
  double x_len = magnitude(x_axis);
  if (x_len < 1e-6 || !std::isfinite(x_len)) {
    ref = {1.0, 0.0, 0.0};
    x_axis = cross(ref, z_axis);
    x_len = magnitude(x_axis);
  }
  if (x_len > 0.0 && std::isfinite(x_len)) {
    x_axis = x_axis / x_len;
  } else {
    x_axis = {1.0, 0.0, 0.0};
  }
  Vec3 y_axis = cross(z_axis, x_axis);
  return {x_axis, y_axis, z_axis};
}

// Distance-based visual scaling thresholds (in meters, before VISUAL_SCALE_FACTOR)
constexpr double NEAR_NUCLEUS_DISTANCE = 2.5e-13;  // Close to nucleus
constexpr double FAR_NUCLEUS_DISTANCE = 2.5e-12;   // Far from nucleus
constexpr double NEAR_SCALE_FACTOR = 0.5;          // Scale visuals to half size when near
constexpr double FAR_SCALE_FACTOR = 2.0;           // Scale visuals to double size when far

// Calculate distance-based scale factor for visual elements
// Returns a scale multiplier based on particle distance from origin (nucleus)
double calculateDistanceScale(const Vec3 &position) {
  double distance = magnitude(position);

  if (distance <= NEAR_NUCLEUS_DISTANCE) {
    return NEAR_SCALE_FACTOR;
  } else if (distance >= FAR_NUCLEUS_DISTANCE) {
    return FAR_SCALE_FACTOR;
  } else {
    // Smooth transition between near and far using smoothstep
    double t = (distance - NEAR_NUCLEUS_DISTANCE) / (FAR_NUCLEUS_DISTANCE - NEAR_NUCLEUS_DISTANCE);
    t = std::clamp(t, 0.0, 1.0);
    // Smoothstep interpolation for smoother transition
    double smoothT = t * t * (3.0 - 2.0 * t);
    return NEAR_SCALE_FACTOR + smoothT * (FAR_SCALE_FACTOR - NEAR_SCALE_FACTOR);
  }
}

#if CALCULATE_MAGNET_DIR_IN_RENDER_THREAD
constexpr double MAGNET_DIR_MIN_FIELD_SQ = 1e-28;       // Ignore tiny fields to avoid noise
constexpr double MAGNET_DIR_SMOOTH_ALPHA = 0.15;        // Blend factor steering dipole axis toward magnetic field
constexpr double MAGNET_DIR_MIN_BLEND_NORM_SQ = 1e-30;  // Guard against normalization of near-zero vectors
constexpr double MAGNET_DIR_MAX_DELTA_RAD = PI / 180.0;
#endif

#if ENABLE_RENDER_PROFILING
std::ofstream &renderProfileLogStream() {
  static std::ofstream stream;
  static std::once_flag init_flag;
  std::call_once(init_flag, []() {
    std::error_code ec;
    std::filesystem::create_directories("logs", ec);
    std::filesystem::path path = std::filesystem::path("logs") / "render-profile.log";
    stream.open(path, std::ios::out | std::ios::app);
  });
  return stream;
}

void writeRenderProfileLog(const std::string &text) {
  auto &stream = renderProfileLogStream();
  if (!stream.is_open()) return;
  stream << text;
  stream.flush();
}
#endif

#if CALCULATE_MAGNET_DIR_IN_RENDER_THREAD
Vec3 safeNormalize(const Vec3 &v, const Vec3 &fallback) {
  double mag_sq = magnitude_sq(v);
  if (!std::isfinite(mag_sq) || mag_sq < 1e-24) return fallback;
  double inv_mag = 1.0 / std::sqrt(mag_sq);
  return v * inv_mag;
}

Vec3 rotateTowards(const Vec3 &current, const Vec3 &target, double max_angle_rad) {
  double dot_val = std::clamp(dot(current, target), -1.0, 1.0);
  double angle = std::acos(dot_val);
  if (!std::isfinite(angle) || angle < 1e-8) return target;
  if (angle <= max_angle_rad) return target;

  Vec3 axis = cross(current, target);
  double axis_mag = magnitude(axis);
  if (axis_mag < 1e-10) {
    Vec3 reference = (std::abs(current[0]) < 0.9) ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
    axis = cross(current, reference);
    axis_mag = magnitude(axis);
    if (axis_mag < 1e-10) {
      reference = {0.0, 0.0, 1.0};
      axis = cross(current, reference);
      axis_mag = magnitude(axis);
      if (axis_mag < 1e-10) return target;
    }
  }
  axis = axis / axis_mag;

  double cos_step = std::cos(max_angle_rad);
  double sin_step = std::sin(max_angle_rad);
  Vec3 term1 = current * cos_step;
  Vec3 term2 = cross(axis, current) * sin_step;
  Vec3 term3 = axis * dot(axis, current) * (1.0 - cos_step);
  Vec3 rotated = term1 + term2 + term3;
  return safeNormalize(rotated, target);
}

// Update intrinsic magnetic moment in render instead of physics calc thread because want a slow
// animation of direction updates.  Max 1 degree per rendered frame.
void updateMagnetDirectionDuringRender(Particle &p) {
  Vec3 B_field = p.B_field_log;
  double B_field_mag_sq = magnitude_sq(B_field);
  if (!std::isfinite(B_field_mag_sq) || B_field_mag_sq <= MAGNET_DIR_MIN_FIELD_SQ) return;

  Vec3 default_axis{0.0, 1.0, 0.0};
  Vec3 current_dir = safeNormalize(p.magnet_dir, default_axis);
  Vec3 desired_dir = safeNormalize(B_field, current_dir);
  Vec3 blended_dir = current_dir * (1.0 - MAGNET_DIR_SMOOTH_ALPHA) + desired_dir * MAGNET_DIR_SMOOTH_ALPHA;
  double blended_mag_sq = magnitude_sq(blended_dir);
  if (!std::isfinite(blended_mag_sq) || blended_mag_sq < MAGNET_DIR_MIN_BLEND_NORM_SQ)
    blended_dir = desired_dir;
  else
    blended_dir = blended_dir / std::sqrt(blended_mag_sq);

  Vec3 limited_dir = rotateTowards(current_dir, blended_dir, MAGNET_DIR_MAX_DELTA_RAD);
  p.magnet_dir = limited_dir;
}
#endif

void updateForceLineActor(const Vec3 &force, vtkActor *actor, vtkTransform *transform, const Vec3 &scaled_pos,
                          double distance_scale = 1.0) {
  if (!actor || !transform) return;

  double force_mag = magnitude(force);
  if (!std::isfinite(force_mag) || force_mag < FORCE_LINE_MIN_VISIBLE_FORCE) {
    actor->SetVisibility(false);
    return;
  }

  double length = force_mag * FORCE_LINE_VISUAL_SCALE * distance_scale;
  length = std::clamp(length, FORCE_LINE_MIN_LENGTH * distance_scale, FORCE_LINE_MAX_LENGTH * distance_scale);

  Vec3 dir = normalize(force);
  Vec3 ref_up{0.0, 0.0, 1.0};
  if (std::abs(dot(dir, ref_up)) > 0.98) {
    ref_up = {0.0, 1.0, 0.0};
  }

  Vec3 y_axis = cross(ref_up, dir);
  double y_len = magnitude(y_axis);
  if (y_len < 1e-12) {
    actor->SetVisibility(false);
    return;
  }
  y_axis = y_axis / y_len;
  Vec3 z_axis = cross(dir, y_axis);

  Vec3 base_pos = scaled_pos + dir * FORCE_LINE_BASE_OFFSET * distance_scale;

  vtkNew<vtkMatrix4x4> matrix;
  matrix->Identity();
  // Fill the 3x4 transform matrix one row at a time: columns 0–2 hold the
  // scaled axes (direction, perpendicular thickness vectors) and column 3
  // stores the translation to the base of the line.
  for (int row = 0; row < 3; ++row) {
    matrix->SetElement(row, 0, dir[row] * length);
    matrix->SetElement(row, 1, y_axis[row] * FORCE_LINE_THICKNESS * distance_scale);
    matrix->SetElement(row, 2, z_axis[row] * FORCE_LINE_THICKNESS * distance_scale);
    matrix->SetElement(row, 3, base_pos[row]);
  }
  transform->SetMatrix(matrix);
  actor->SetPosition(0.0, 0.0, 0.0);
  actor->SetVisibility(true);
}

void updateParticleTransform(Particle &p, const Vec3 &scaled_pos, double scale, double charge_ratio) {
  if (!p.actor) return;
  if (p.actor_transform) {
    OrthonormalBasis basis = buildBasisFromDirection(p.magnet_dir);
    double sx = scale * p.actor_local_scale[0];
    double sy = scale * p.actor_local_scale[1];
    double sz = scale * p.actor_local_scale[2];

    vtkNew<vtkMatrix4x4> matrix;
    matrix->Identity();
    for (int row = 0; row < 3; ++row) {
      matrix->SetElement(row, 0, basis.x_axis[row] * sx);
      matrix->SetElement(row, 1, basis.y_axis[row] * sy);
      matrix->SetElement(row, 2, basis.z_axis[row] * sz);
      matrix->SetElement(row, 3, scaled_pos[row]);
    }
    p.actor_transform->SetMatrix(matrix);
  } else {
    p.actor->SetPosition(scaled_pos[0], scaled_pos[1], scaled_pos[2]);
    p.actor->SetScale(scale, scale, scale);
  }
  p.actor->GetProperty()->SetOpacity(charge_ratio);
}

void updateParticleLabelActor(Particle &p, const Vec3 &scaled_pos, double distance_scale, bool particle_labels_visible) {
  if (!p.label_actor) return;
  Vec3 label_pos = scaled_pos + Vec3{0.0, PARTICLE_LABEL_VERTICAL_OFFSET * distance_scale, 0.0};
  double label_scale = PARTICLE_LABEL_BASE_SCALE * distance_scale;
  p.label_actor->SetPosition(label_pos[0], label_pos[1], label_pos[2]);
  p.label_actor->SetScale(label_scale, label_scale, label_scale);
  p.label_actor->SetVisibility(particle_labels_visible);
}

void updateSourceForceLines(Particle &p, const Vec3 &scaled_pos, double distance_scale,
                            bool show_source_force_lines) {
  if (!show_source_force_lines) {
    if (p.proton_force_actor) p.proton_force_actor->SetVisibility(false);
    if (p.electron_force_actor) p.electron_force_actor->SetVisibility(false);
    return;
  }

  updateForceLineActor(p.e_f_from_protons_for_vis, p.proton_force_actor, p.proton_force_transform, scaled_pos,
                       distance_scale);
  updateForceLineActor(p.e_f_from_elctrns_for_vis, p.electron_force_actor, p.electron_force_transform, scaled_pos,
                       distance_scale);
}

void updateAggregateForceLines(Particle &p, const Vec3 &scaled_pos, double distance_scale) {
  struct ForceLineInput {
    const Vec3 *force;
    vtkActor *actor;
    vtkTransform *transform;
  };

  const ForceLineInput inputs[] = {
      {&p.electric_force_log, p.total_electric_force_actor, p.total_electric_force_transform},
      {&p.total_force, p.total_force_actor, p.total_force_transform},
      {&p.dipole_dipole_force_log, p.dipole_dipole_force_actor, p.dipole_dipole_force_transform},
      {&p.lorentz_force, p.moving_charge_force_actor, p.moving_charge_force_transform},
      {&p.dipole_with_moving_charge_forces_log, p.dipole_with_moving_charge_forces_actor,
       p.dipole_with_moving_charge_forces_transform},
  };

  for (const auto &input : inputs) {
    updateForceLineActor(*input.force, input.actor, input.transform, scaled_pos, distance_scale);
  }
}

void updateMagneticFieldActor(Particle &p, const Vec3 &scaled_pos) {
  if (!p.magnetic_field_actor || !p.magnetic_field_transform) return;

  double strength_ratio = 0.0;
  if (p.base_magnet > 0.0) {
    strength_ratio = p.magnet_strength / (2.0 * p.base_magnet);
  }
  strength_ratio = std::clamp(strength_ratio, 0.0, 1.0);

  if (strength_ratio < MAG_FIELD_MIN_VIS_STRENGTH) {
    p.magnetic_field_actor->SetVisibility(false);
    return;
  }

  OrthonormalBasis basis = buildBasisFromDirection(p.magnet_dir);
  double scale_factor =
      MAG_FIELD_BASE_SCALE *
      (MAG_FIELD_MIN_SCALE_FACTOR + (MAG_FIELD_MAX_SCALE_FACTOR - MAG_FIELD_MIN_SCALE_FACTOR) * strength_ratio);

  vtkNew<vtkMatrix4x4> matrix;
  matrix->Identity();
  for (int row = 0; row < 3; ++row) {
    matrix->SetElement(row, 0, basis.x_axis[row] * scale_factor);
    matrix->SetElement(row, 1, basis.y_axis[row] * scale_factor);
    matrix->SetElement(row, 2, basis.z_axis[row] * scale_factor);
    matrix->SetElement(row, 3, scaled_pos[row]);
  }
  p.magnetic_field_transform->SetMatrix(matrix);

  double opacity = MAG_FIELD_MIN_OPACITY + (MAG_FIELD_MAX_OPACITY - MAG_FIELD_MIN_OPACITY) * strength_ratio;
  p.magnetic_field_actor->GetProperty()->SetOpacity(opacity);
  p.magnetic_field_actor->SetVisibility(true);
}
}  // namespace

void updateParticleActors(SimContext *ctx) {
#if ENABLE_RENDER_PROFILING
  using Clock = std::chrono::steady_clock;
  const auto frame_start = Clock::now();
  double frame_worst_particle_us = 0.0;
  size_t frame_worst_particle_idx = 0;
  ParticleType frame_worst_particle_type = ELECTRON;
#endif

  const bool show_source_force_lines = ctx->show_source_force_lines.load();
  bool particle_labels_visible = updateParticleLabelVisibility();

  for (size_t i = 0; i < ctx->particles.size(); ++i) {
#if ENABLE_RENDER_PROFILING
    const auto particle_start = Clock::now();
#endif
    auto &p = ctx->particles[i];
#if CALCULATE_MAGNET_DIR_IN_RENDER_THREAD
    updateMagnetDirectionDuringRender(p);
#endif
    Vec3 scaled_pos = p.pos * VISUAL_SCALE_FACTOR;
    double distance_scale = calculateDistanceScale(p.pos);
    double charge_ratio = std::abs(p.charge) / (2.0 * E_CHARGE);
    constexpr double PARTICLE_MIN_SCALE = 0.6;
    constexpr double PARTICLE_MAX_SCALE_FACTOR = 2.4;
    double scale = (PARTICLE_MIN_SCALE + PARTICLE_MAX_SCALE_FACTOR * charge_ratio) * distance_scale;
    constexpr double PARTICLE_MIN_OPACITY = 0.6;
    charge_ratio = std::clamp(charge_ratio, PARTICLE_MIN_OPACITY, 1.0);
    updateParticleTransform(p, scaled_pos, scale, charge_ratio);
    updateParticleTails(ctx, p, scaled_pos, static_cast<int>(i), distance_scale);
    updateParticleLabelActor(p, scaled_pos, distance_scale, particle_labels_visible);
    updateSourceForceLines(p, scaled_pos, distance_scale, show_source_force_lines);
    updateAggregateForceLines(p, scaled_pos, distance_scale);
    updateMagneticFieldActor(p, scaled_pos);

#if ENABLE_RENDER_PROFILING
    const auto particle_end = Clock::now();
    const double particle_us = std::chrono::duration<double, std::micro>(particle_end - particle_start).count();
    if (particle_us > frame_worst_particle_us) {
      frame_worst_particle_us = particle_us;
      frame_worst_particle_idx = i;
      frame_worst_particle_type = p.type;
    }
#endif
  }

#if ENABLE_RENDER_PROFILING
  const auto frame_end = Clock::now();
  const double frame_ms = std::chrono::duration<double, std::milli>(frame_end - frame_start).count();

  constexpr double PROFILE_LOG_INTERVAL_MS = 2000.0;
  static auto last_profile_report = Clock::now();
  static double accum_frame_ms = 0.0;
  static int accum_frame_count = 0;
  static double worst_frame_ms = 0.0;
  static double worst_particle_us = 0.0;
  static size_t worst_particle_idx = 0;
  static ParticleType worst_particle_type = ELECTRON;

  accum_frame_ms += frame_ms;
  accum_frame_count += 1;
  if (frame_ms > worst_frame_ms) {
    worst_frame_ms = frame_ms;
  }
  if (frame_worst_particle_us > worst_particle_us) {
    worst_particle_us = frame_worst_particle_us;
    worst_particle_idx = frame_worst_particle_idx;
    worst_particle_type = frame_worst_particle_type;
  }

  const double ms_since_last = std::chrono::duration<double, std::milli>(frame_end - last_profile_report).count();
  if (ms_since_last >= PROFILE_LOG_INTERVAL_MS) {
    double avg_frame_ms = accum_frame_count > 0 ? accum_frame_ms / static_cast<double>(accum_frame_count) : 0.0;
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(3) << "avg " << avg_frame_ms << " ms, worst " << worst_frame_ms << " ms"
        << ", slowest particle " << (worst_particle_type == ELECTRON ? 'E' : 'P') << worst_particle_idx << " took "
        << std::setprecision(2) << worst_particle_us / 1000.0 << " ms\n";
    writeRenderProfileLog(oss.str());

    accum_frame_ms = 0.0;
    accum_frame_count = 0;
    worst_frame_ms = 0.0;
    worst_particle_us = 0.0;
    worst_particle_idx = 0;
    worst_particle_type = ELECTRON;
    last_profile_report = frame_end;
  }
#endif
}

void SetupScene(vtkRenderer *renderer, const SimContext &ctx) {
  for (const auto &p : ctx.particles) {
    renderer->AddActor(p.actor);
    renderer->AddActor(p.electron_force_actor);
    renderer->AddActor(p.proton_force_actor);
    renderer->AddActor(p.total_electric_force_actor);
    renderer->AddActor(p.total_force_actor);
    renderer->AddActor(p.dipole_with_moving_charge_forces_actor);
    renderer->AddActor(p.dipole_dipole_force_actor);
    renderer->AddActor(p.moving_charge_force_actor);
    renderer->AddActor(p.magnetic_field_actor);
    if (p.label_actor) {
      renderer->AddActor(p.label_actor);
    }
  }
  vtkNew<vtkAxesActor> axes;
  axes->SetTotalLength(8.0, 8.0, 8.0);
  axes->SetShaftTypeToLine();
  axes->SetNormalizedTipLength(0.0, 0.0, 0.0);
  axes->GetXAxisCaptionActor2D()->GetCaptionTextProperty()->SetFontSize(4);
  axes->GetYAxisCaptionActor2D()->GetCaptionTextProperty()->SetFontSize(4);
  axes->GetZAxisCaptionActor2D()->GetCaptionTextProperty()->SetFontSize(4);
  vtkNew<vtkTextProperty> axisLabelProperty;
  axisLabelProperty->SetOpacity(0.1);
  axes->GetXAxisCaptionActor2D()->SetCaptionTextProperty(axisLabelProperty);
  axes->GetYAxisCaptionActor2D()->SetCaptionTextProperty(axisLabelProperty);
  axes->GetZAxisCaptionActor2D()->SetCaptionTextProperty(axisLabelProperty);
  renderer->AddActor(axes);
  renderer->SetBackground(0.0, 0.0, 0.0);
}

/*
 * SetupCamera
 * --------------------------------------
 * Establishes a sensible initial camera for the current scene and renderer.
 *
 * What this does and why:
 * - ResetCamera():
 *     Fits the camera frustum to include the bounds of all visible props
 *     (actors) currently added to the renderer. VTK computes a focal point
 *     and a distance from that point so the entire scene is visible with the
 *     camera’s current view angle (FOV). This is a deterministic “good
 *     starting point” regardless of how many particles are spawned.
 *
 * - Dolly(0.4):
 *     A dolly factor < 1.0 moves the camera closer to the focal point along
 *     the view vector; > 1.0 moves it away. Applying this immediately after
 *     ResetCamera() keeps the scene framed but adds a slightly tighter view
 *     that feels more immersive. The focal point remains the same; only the
 *     camera position changes along the view direction.
 *
 * - ResetCameraClippingRange():
 *     After moving/rotating the camera, recomputes near/far clip planes so the
 *     scene isn’t inadvertently clipped by an outdated range. This is
 *     especially important after Dolly()
 *     because it changes the camera distance significantly.
 *
 * Notes / customization:
 * - Field of view (FOV): This function does not set FOV explicitly; VTK’s
 *   camera defaults to a view angle of ~30°. You can make the FOV wider/narrower
 *   by calling SetViewAngle(degrees):
 *       renderer->GetActiveCamera()->SetViewAngle(35.0); // example
 *
 * - Fixed view example:
 *   To enforce a specific pose rather than the automatic ResetCamera() pose,
 *   directly set it:
 *       auto cam = renderer->GetActiveCamera();
 *       cam->SetPosition(0.0, 0.0, 5.0);
 *       cam->SetFocalPoint(0.0, 0.0, 0.0);
 *       cam->SetViewUp(0.0, 1.0, 0.0);
 *       renderer->ResetCameraClippingRange();
 *
 * - Coordinate scale:
 *   The simulation uses world-space meters, but visualization often scales
 *   particle positions (see VISUAL_SCALE_FACTOR). ResetCamera() and Dolly()
 *   operate in whatever coordinates the actors use; no additional conversion
 *   is required here.
 */
void SetupCamera(vtkRenderer *renderer, SimContext &ctx) {
  // Fit the camera to all visible actors so the scene is fully in view.
  renderer->ResetCamera();

  // Nudge the camera closer for a tighter initial framing.
  constexpr double INITIAL_CAMERA_DOLLY = 100;  // < 1.0 zooms out, > 1 zooms in.
  vtkCamera *camera = renderer->GetActiveCamera();
  if (camera) {
    camera->Dolly(INITIAL_CAMERA_DOLLY);
  }

  // Ensure near/far clipping planes match the new camera position.
  renderer->ResetCameraClippingRange();

  if (camera) {
    double pos[3];
    double focal[3];
    double view_up[3];
    camera->GetPosition(pos);
    camera->GetFocalPoint(focal);
    camera->GetViewUp(view_up);
    ctx.initial_camera_position = {pos[0], pos[1], pos[2]};
    ctx.initial_camera_focal_point = {focal[0], focal[1], focal[2]};
    ctx.initial_camera_view_up = {view_up[0], view_up[1], view_up[2]};
    ctx.has_initial_camera_pose = true;
  }
}

void RestoreInitialCameraPose(vtkRenderer *renderer, const SimContext &ctx) {
  if (!renderer || !ctx.has_initial_camera_pose) {
    return;
  }

  vtkCamera *camera = renderer->GetActiveCamera();
  if (!camera) {
    return;
  }

  camera->SetPosition(ctx.initial_camera_position[0], ctx.initial_camera_position[1], ctx.initial_camera_position[2]);
  camera->SetFocalPoint(ctx.initial_camera_focal_point[0], ctx.initial_camera_focal_point[1],
                        ctx.initial_camera_focal_point[2]);
  camera->SetViewUp(ctx.initial_camera_view_up[0], ctx.initial_camera_view_up[1], ctx.initial_camera_view_up[2]);
  renderer->ResetCameraClippingRange();
}

void StartCameraOrbit(SimContext &ctx) {
  if (!ctx.renderer) {
    return;
  }

  vtkCamera *camera = ctx.renderer->GetActiveCamera();
  if (!camera) {
    return;
  }

  // Capture current camera position to orbit from there
  double pos[3], focal[3], view_up[3];
  camera->GetPosition(pos);
  camera->GetFocalPoint(focal);
  camera->GetViewUp(view_up);

  ctx.orbit_start_position = {pos[0], pos[1], pos[2]};
  ctx.orbit_focal_point = {focal[0], focal[1], focal[2]};
  ctx.orbit_view_up = {view_up[0], view_up[1], view_up[2]};

  ctx.camera_orbit_active = true;
  ctx.orbit_start_time = std::chrono::steady_clock::now();
}

void UpdateCameraOrbit(vtkRenderer *renderer, SimContext &ctx) {
  if (!ctx.camera_orbit_active) {
    return;
  }

  vtkCamera *camera = renderer->GetActiveCamera();
  if (!camera) {
    ctx.camera_orbit_active = false;
    return;
  }

  // Calculate elapsed time and progress
  auto now = std::chrono::steady_clock::now();
  double elapsed_seconds = std::chrono::duration<double>(now - ctx.orbit_start_time).count();

  // Check if orbit is complete
  if (elapsed_seconds >= ctx.orbit_duration_seconds) {
    // Restore to starting position and stop
    camera->SetPosition(ctx.orbit_start_position[0], ctx.orbit_start_position[1], ctx.orbit_start_position[2]);
    camera->SetFocalPoint(ctx.orbit_focal_point[0], ctx.orbit_focal_point[1], ctx.orbit_focal_point[2]);
    camera->SetViewUp(ctx.orbit_view_up[0], ctx.orbit_view_up[1], ctx.orbit_view_up[2]);
    renderer->ResetCameraClippingRange();
    ctx.camera_orbit_active = false;
    return;
  }

  // Calculate orbit progress (0.0 to 1.0)
  double progress = elapsed_seconds / ctx.orbit_duration_seconds;
  double angle_radians = progress * 2.0 * PI;  // Full circle

  // Get vector from focal point to orbit start camera position
  Vec3 to_camera = ctx.orbit_start_position - ctx.orbit_focal_point;

  // Use the orbit view up as the rotation axis (typically Y-axis)
  Vec3 up_axis = ctx.orbit_view_up;

  // Project to_camera onto the plane perpendicular to up_axis to get the orbital plane
  Vec3 to_camera_in_plane = to_camera - up_axis * dot(to_camera, up_axis);
  double height_above_plane = dot(to_camera, up_axis);

  // Create two perpendicular vectors in the orbital plane
  Vec3 x_axis = normalize(to_camera_in_plane);
  Vec3 y_axis = normalize(cross(up_axis, x_axis));

  // Calculate new camera position using circular motion in the plane
  double plane_radius = magnitude(to_camera_in_plane);
  Vec3 offset_in_plane =
      x_axis * (plane_radius * std::cos(angle_radians)) + y_axis * (plane_radius * std::sin(angle_radians));
  Vec3 new_position = ctx.orbit_focal_point + offset_in_plane + up_axis * height_above_plane;

  // Update camera position while keeping focal point and up vector constant
  camera->SetPosition(new_position[0], new_position[1], new_position[2]);
  camera->SetFocalPoint(ctx.orbit_focal_point[0], ctx.orbit_focal_point[1], ctx.orbit_focal_point[2]);
  camera->SetViewUp(ctx.orbit_view_up[0], ctx.orbit_view_up[1], ctx.orbit_view_up[2]);

  renderer->ResetCameraClippingRange();
}

void UpdateProximityCameraFocus(SimContext &ctx) {
  // Check if proximity camera is enabled
  if (!ctx.proximity_camera_enabled.load()) {
    // If it was active, restore the camera
    if (ctx.proximity_camera_active) {
      vtkRenderer *renderer = ctx.renderer;
      vtkCamera *camera = renderer ? renderer->GetActiveCamera() : nullptr;
      if (camera) {
        camera->SetPosition(ctx.proximity_camera_restore_position[0], ctx.proximity_camera_restore_position[1],
                            ctx.proximity_camera_restore_position[2]);
        camera->SetFocalPoint(ctx.proximity_camera_restore_focal[0], ctx.proximity_camera_restore_focal[1],
                              ctx.proximity_camera_restore_focal[2]);
        camera->SetViewUp(ctx.proximity_camera_restore_view_up[0], ctx.proximity_camera_restore_view_up[1],
                          ctx.proximity_camera_restore_view_up[2]);
        renderer->ResetCameraClippingRange();
      }
      ctx.proximity_camera_active = false;
    }
    return;
  }

  vtkRenderer *renderer = ctx.renderer;
  if (!renderer) {
    return;
  }

  vtkCamera *camera = renderer->GetActiveCamera();
  if (!camera) {
    return;
  }

  double min_dist_sq = ctx.min_particle_dist_sq.load();
  bool close_enough = std::isfinite(min_dist_sq) && min_dist_sq > 0.0 &&
                      min_dist_sq <= PROXIMITY_CAMERA_TRIGGER_DIST_SQ;
  bool slowing = ctx.is_proximity_slowed.load();
  bool should_focus = slowing || close_enough;

  if (!should_focus) {
    if (ctx.proximity_camera_active) {
      camera->SetPosition(ctx.proximity_camera_restore_position[0], ctx.proximity_camera_restore_position[1],
                          ctx.proximity_camera_restore_position[2]);
      camera->SetFocalPoint(ctx.proximity_camera_restore_focal[0], ctx.proximity_camera_restore_focal[1],
                            ctx.proximity_camera_restore_focal[2]);
      camera->SetViewUp(ctx.proximity_camera_restore_view_up[0], ctx.proximity_camera_restore_view_up[1],
                        ctx.proximity_camera_restore_view_up[2]);
      renderer->ResetCameraClippingRange();
      ctx.proximity_camera_active = false;
    }
    return;
  }

  if (ctx.particles.size() < 2) {
    return;
  }

  size_t idx1 = ctx.closest_particle_idx1.load();
  size_t idx2 = ctx.closest_particle_idx2.load();
  if (idx1 >= ctx.particles.size() || idx2 >= ctx.particles.size() || idx1 == idx2) {
    return;
  }

  Particle &p1 = ctx.particles[idx1];
  Particle &p2 = ctx.particles[idx2];

  Vec3 p1_visual = p1.pos * VISUAL_SCALE_FACTOR;
  Vec3 p2_visual = p2.pos * VISUAL_SCALE_FACTOR;
  Vec3 midpoint = (p1_visual + p2_visual) * 0.5;
  Vec3 separation = p2_visual - p1_visual;
  double separation_mag = magnitude(separation);
  if (!std::isfinite(separation_mag)) {
    separation_mag = 0.0;
  }

  if (!ctx.proximity_camera_active) {
    double pos[3], focal[3], view_up[3];
    camera->GetPosition(pos);
    camera->GetFocalPoint(focal);
    camera->GetViewUp(view_up);
    ctx.proximity_camera_restore_position = {pos[0], pos[1], pos[2]};
    ctx.proximity_camera_restore_focal = {focal[0], focal[1], focal[2]};
    ctx.proximity_camera_restore_view_up = {view_up[0], view_up[1], view_up[2]};

    Vec3 dir = ctx.proximity_camera_restore_position - ctx.proximity_camera_restore_focal;
    double dir_len = magnitude(dir);
    if (!std::isfinite(dir_len) || dir_len < 1e-6) {
      dir = {0.0, 0.0, 1.0};
      dir_len = 1.0;
    } else {
      dir = dir / dir_len;
    }
    ctx.proximity_camera_view_dir = dir;
    ctx.proximity_camera_restore_distance = dir_len;
    ctx.proximity_camera_smoothed_position = ctx.proximity_camera_restore_position;
    ctx.proximity_camera_smoothed_focal = ctx.proximity_camera_restore_focal;
    ctx.proximity_camera_active = true;
    ctx.camera_orbit_active = false;
  }

  double baseline_dist = ctx.proximity_camera_restore_distance;
  if (!std::isfinite(baseline_dist) || baseline_dist <= 0.0) {
    baseline_dist = separation_mag > 0.0 ? separation_mag * PROXIMITY_CAMERA_DISTANCE_FACTOR : 1.0;
  }

  double coverage_dist =
      std::max(separation_mag * PROXIMITY_CAMERA_DISTANCE_FACTOR, PROXIMITY_CAMERA_MIN_DISTANCE);
  double zoom_dist = std::max(baseline_dist * PROXIMITY_CAMERA_ZOOM_RATIO, PROXIMITY_CAMERA_MIN_DISTANCE);
  double target_dist = std::max(coverage_dist, zoom_dist);
  target_dist = std::min(target_dist, baseline_dist);
  if (!std::isfinite(target_dist) || target_dist <= 0.0) {
    target_dist = baseline_dist;
  }

  Vec3 view_dir = ctx.proximity_camera_view_dir;
  double view_len_sq = magnitude_sq(view_dir);
  if (!std::isfinite(view_len_sq) || view_len_sq < 1e-12) {
    view_dir = {0.0, 0.0, 1.0};
  }

  Vec3 desired_pos = midpoint + view_dir * target_dist;
  Vec3 desired_focal = midpoint;

  ctx.proximity_camera_smoothed_position =
      lerpVec3(ctx.proximity_camera_smoothed_position, desired_pos, PROXIMITY_CAMERA_SMOOTH_ALPHA);
  ctx.proximity_camera_smoothed_focal =
      lerpVec3(ctx.proximity_camera_smoothed_focal, desired_focal, PROXIMITY_CAMERA_SMOOTH_ALPHA);

  Vec3 new_pos = ctx.proximity_camera_smoothed_position;
  Vec3 new_focal = ctx.proximity_camera_smoothed_focal;

  camera->SetPosition(new_pos[0], new_pos[1], new_pos[2]);
  camera->SetFocalPoint(new_focal[0], new_focal[1], new_focal[2]);
  camera->SetViewUp(ctx.proximity_camera_restore_view_up[0], ctx.proximity_camera_restore_view_up[1],
                    ctx.proximity_camera_restore_view_up[2]);
  renderer->ResetCameraClippingRange();
}
