#pragma once

// ===========================================================================
// Один шаг по времени: температура -> силы -> скорость -> столкновение/перенос.
// ===========================================================================

#include <cstdlib>

#include "diagnostics.h"
#include "temperature.h"
#include "velocity.h"

void take_step() {
    compute_temperature();
    compute_body_force();
    compute_temp_velocity();
    compute_real_velocity();
    compute_total_force();
    compute_source_term();
    compute_pressure();
    evolution_momentum_df();
    evolution_temperature_df();
}
