@makekernel fastgtpsa=true function track_aperture_rectangular!(i, coords::Coords, x1, x2, y1, y2)
  v, state = _particle_arrays(i, coords)

  state[i] = vifelse(v[i,XI] < x1, STATE_LOST_NEG_X, state[i])
  state[i] = vifelse(v[i,XI] > x2, STATE_LOST_POS_X, state[i])
  state[i] = vifelse(v[i,YI] < y1, STATE_LOST_NEG_Y, state[i])
  state[i] = vifelse(v[i,YI] > y2, STATE_LOST_POS_Y, state[i])
end

#

@makekernel fastgtpsa=true function track_aperture_elliptical!(i, coords::Coords, x1, x2, y1, y2)
  v, state = _particle_arrays(i, coords)

  x = (2*v[i,XI] - (x2 + x1)) / (x2 - x1)
  y = (2*v[i,YI] - (y2 + y1)) / (y2 - y1)
  r = x*x + y*y
  abs_x = abs(x)
  abs_y = abs(y)

  state[i] = vifelse((x2 < x1) | (y2 < y1), STATE_LOST, state[i])
  state[i] = vifelse((r > 1) & (abs_x ≥ abs_y) & (x > 0), STATE_LOST_POS_X, state[i])
  state[i] = vifelse((r > 1) & (abs_x ≥ abs_y) & (x < 0), STATE_LOST_NEG_X, state[i])
  state[i] = vifelse((r > 1) & (abs_y ≥ abs_x) & (y > 0), STATE_LOST_POS_Y, state[i])
  state[i] = vifelse((r > 1) & (abs_y ≥ abs_x) & (y < 0), STATE_LOST_NEG_Y, state[i])
end
