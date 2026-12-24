# =========== HELPER FUNCTIONS ============= #
@inline function integration_launcher(ker, params, photon_params, tm, universalparams)
  if tm isa AbstractSymplectic
    order = tm.order
    opt_scheme = tm.opt_scheme ? Val{true}() : Val{false}()
  elseif tm isa Exact
    order = 2
    opt_scheme = Val{false}()
  else
    error("integration_launcher only compatible with tracking methods <: AbstractSymplectic, or Exact")
  end
  L = universalparams.L
  n_steps = universalparams.n_steps
  ds_step = universalparams.ds_step
  L_slice = universalparams.L_slice # L, or the length of a slice of the element
  ds_step ≈ L_slice / n_steps || error(lazy"Inconsistent ds_step/n_steps: !(ds_step ≈ L_slice / n_steps) -> !($ds_step ≈ $L_slice / $n_steps)")
  if order == 2
    return make_kernel_call(BeamTracking.order_two_integrator!, (ker, params, photon_params, ds_step, n_steps, opt_scheme, L))
  elseif order == 4
    return make_kernel_call(BeamTracking.order_four_integrator!, (ker, params, photon_params, ds_step, n_steps, opt_scheme, L))
  elseif order == 6
    return make_kernel_call(BeamTracking.order_six_integrator!, (ker, params, photon_params, ds_step, n_steps, opt_scheme, L))
  elseif order == 8
    return make_kernel_call(BeamTracking.order_eight_integrator!, (ker, params, photon_params, ds_step, n_steps, opt_scheme, L))
  elseif order == 10
    return make_kernel_call(BeamTracking.order_ten_integrator!, (ker, params, photon_params, ds_step, n_steps, opt_scheme, L))
  else
    error(lazy"Integration order $order not supported")
  end
end
