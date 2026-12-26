#pragma once

// Reference TEMPO2 matrix_plug.C getLabel() display labels for fit columns.
// Shared by the CLI matrix snapshot and the Python bindings.

#include <string>

namespace phametron {

class TimingModel;

/// Display label for one fit column: YOFF, JUMP_<n>, _DM_/_CM_<mjd>, or the
/// parameter's reference shortlabel/array conventions.
std::string reference_display_label(const TimingModel& model,
                                    const std::string& enum_label,
                                    int counter);

} // namespace phametron
