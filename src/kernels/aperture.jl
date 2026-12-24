@makekernel fastgtpsa=true function track_aperture_rectangular!(i, coords::Coords, x1, x2, y1, y2)
  v = coords.v

  coords.state[i] = vifelse(scalar(v[i,XI]) < scalar(x1), STATE_LOST_NEG_X, coords.state[i])
  coords.state[i] = vifelse(scalar(v[i,XI]) > scalar(x2), STATE_LOST_POS_X, coords.state[i])
  coords.state[i] = vifelse(scalar(v[i,YI]) < scalar(y1), STATE_LOST_NEG_Y, coords.state[i])
  coords.state[i] = vifelse(scalar(v[i,YI]) > scalar(y2), STATE_LOST_POS_Y, coords.state[i])
end

#

@makekernel fastgtpsa=true function track_aperture_elliptical!(i, coords::Coords, x1, x2, y1, y2)
  v = coords.v

  x = scalar((2*v[i,XI] - (x2 + x1)) / (x2 - x1))
  y = scalar((2*v[i,YI] - (y2 + y1)) / (y2 - y1))
  r = x*x + y*y
  abs_x = abs(x)
  abs_y = abs(y)

  coords.state[i] = vifelse((scalar(x2) < scalar(x1)) | (scalar(y2) < scalar(y1)), STATE_LOST, coords.state[i])
  coords.state[i] = vifelse((r > 1) & (abs_x ≥ abs_y) & (x > 0), STATE_LOST_POS_X, coords.state[i])
  coords.state[i] = vifelse((r > 1) & (abs_x ≥ abs_y) & (x < 0), STATE_LOST_NEG_X, coords.state[i])
  coords.state[i] = vifelse((r > 1) & (abs_y ≥ abs_x) & (y > 0), STATE_LOST_POS_Y, coords.state[i])
  coords.state[i] = vifelse((r > 1) & (abs_y ≥ abs_x) & (y < 0), STATE_LOST_NEG_Y, coords.state[i])
end
