# Entry point: builds walkable mesh via regular grid (see build_walkable_grid_mesh.ps1).
param([double]$GridStep = 1.0)
& (Join-Path $PSScriptRoot "build_walkable_grid_mesh.ps1") -GridStep $GridStep
