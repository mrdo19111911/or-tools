// Fragment of routing_ils.cc (textual include, before
// routing_ils_fast_dim_kinds.inc): [d23b] declaration of the check that lets
// GetFastIlsDimensions skip a distance dimension used only by path energy
// costs (defined in routing_ils_fast_energy_model.inc, after the dimension
// kinds it relies on).
namespace {

bool FastIlsEnergyFreeDim(const RoutingModel& model,
                          const RoutingDimension* dim);

}  // namespace
