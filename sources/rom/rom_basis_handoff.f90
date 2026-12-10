!> Compatibility facade for the ROM basis stream and projection APIs.
module rom_basis_handoff
  use rom_basis_projection, only: rom_project_basis, rom_project_test_basis, &
       rom_direct_pod_basis, rom_restrict_scalar_basis, &
       rom_project_velocity_column, rom_project_velocity_cotangent, &
       rom_divergence_norm, rom_bc_residual_norm, rom_weak_continuity_norm, &
       rom_orthonormalize_projected_device, &
       rom_orthonormalize_projected_coupled_device
  use rom_basis_reader, only: rom_receive_basis, rom_receive_petrov_bases
  implicit none
  private

  public :: rom_receive_basis, rom_receive_petrov_bases
  public :: rom_project_basis, rom_project_test_basis, rom_direct_pod_basis
  public :: rom_restrict_scalar_basis, rom_project_velocity_column
  public :: rom_project_velocity_cotangent, rom_divergence_norm
  public :: rom_bc_residual_norm, rom_weak_continuity_norm
  public :: rom_orthonormalize_projected_device
  public :: rom_orthonormalize_projected_coupled_device

end module rom_basis_handoff
