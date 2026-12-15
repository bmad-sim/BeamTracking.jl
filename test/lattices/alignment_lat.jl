using BeamTracking
using Beamlines

@elements begin
  drift1 = Drift(L = 2.0, x_offset = 0.1, y_offset = 0.2, z_offset = 0.3, 
                    x_rot = 0.04, y_rot = 0.05, tilt = 0.06, tracking_method = Exact())

  drift2 = Drift(L = 2.0, tracking_method = Exact())

  # Bmad's sbend with x_offset = 0.1, y_offset = 0.2, z_offset = 0.3, x_pitch = 0.05, y_pitch = -0.04,
  # roll = 0.06, ref_tilt = 0.5. Bmad pivots the pitches at the arc midpoint A and the roll on the chord,
  # BeamTracking (PALS) all rotations at the chord midpoint C: the offsets here are Bmad's plus
  # (R_z(roll) - W)(A - C), A - C = (1 - cos(L g/2))/g (cos(ref_tilt), sin(ref_tilt), 0)
  bend1 = SBend(L = 2.0, g = 0.1, x_offset = 0.09999986019808091, y_offset = 0.2000212269171292,
                    z_offset = 0.301055613428206, x_rot = 0.04, y_rot = 0.05, tilt = 0.06, tilt_ref = 0.5,
                    tracking_method = Exact(), fringe_at = Fringe.NoEnd)

  bend2 = SBend(L = 2.0, g = 0.0, x_offset = 0.1, y_offset = 0.2, z_offset = 0.3, 
                    x_rot = 0.04, y_rot = 0.05, tilt = 0.06, tracking_method = Exact(), fringe_at = Fringe.NoEnd)

  kicker1 = HKicker(L = 2.0, Kn0L = 0.01, x_offset = 0.1, y_offset = 0.2, z_offset = 0.3, 
                    x_rot = 0.04, y_rot = 0.05, tilt = 0.06, tracking_method = Exact(), fringe_at = Fringe.NoEnd)
end

bline_drift1  = Beamline([drift1], pc_ref = 1e6, species_ref=Species("electron"))
bline_drift2  = Beamline([drift2], pc_ref = 1e6, species_ref=Species("electron"))
bline_bend1   = Beamline([bend1], pc_ref = 1e6, species_ref = Species("electron"))
bline_bend2   = Beamline([bend2], pc_ref = 1e6, species_ref = Species("electron"))
bline_kicker1 = Beamline([kicker1], pc_ref = 1e6, species_ref = Species("electron"))
;
