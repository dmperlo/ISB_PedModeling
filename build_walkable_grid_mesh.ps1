# Regular grid over walkable corridor: building footprint minus courtyard hole minus room interiors (strict).
# Emits triangulated quads + portal snaps + 8-neighbor edge list (axis + diagonals per square) for routing.
# Run: powershell -File tools/build_walkable_grid_mesh.ps1 [-GridStep 1.0]

param(
    [double]$GridStep = 1.0
)

$ErrorActionPreference = "Stop"
$root = Split-Path -Parent $PSScriptRoot
$layoutPath = Join-Path $root "ExampleSchoolLayout.json"
$outPath = Join-Path $root "data\walkable_mesh_L1.json"

function Get-Aabb($ring) {
    $xs = @($ring | ForEach-Object { [double]($_)[0] })
    $ys = @($ring | ForEach-Object { [double]($_)[1] })
    return @{
        x0 = ($xs | Measure-Object -Minimum).Minimum
        x1 = ($xs | Measure-Object -Maximum).Maximum
        y0 = ($ys | Measure-Object -Minimum).Minimum
        y1 = ($ys | Measure-Object -Maximum).Maximum
    }
}

function Test-WalkablePoint {
    param(
        [double]$x,
        [double]$y,
        [double]$bx0, [double]$by0, [double]$bx1, [double]$by1,
        [double]$cx0, [double]$cy0, [double]$cx1, [double]$cy1,
        [object[]]$RoomAabbs
    )
    if ($x -lt $bx0 -or $x -gt $bx1 -or $y -lt $by0 -or $y -gt $by1) { return $false }
    if ($x -gt $cx0 -and $x -lt $cx1 -and $y -gt $cy0 -and $y -lt $cy1) { return $false }
    foreach ($r in $RoomAabbs) {
        if ($x -gt $r.x0 -and $x -lt $r.x1 -and $y -gt $r.y0 -and $y -lt $r.y1) { return $false }
    }
    return $true
}

$layout = Get-Content -LiteralPath $layoutPath -Raw | ConvertFrom-Json
$floor = $layout.floors[0]
$elev = [double]$floor.elevation_m
$building = $layout.building
$bw = [double]$building.outerSize_m[0]
$bh = [double]$building.outerSize_m[1]

$outer = Get-Aabb @($floor.circulation.outerBoundary_m)
$court = Get-Aabb @($floor.circulation.courtyardBoundary_m)
$roomAabbs = @($floor.rooms | ForEach-Object { Get-Aabb @($_.boundary_m) })

# Grid index -> linear vertex index
$idxMap = @{}
$script:EdgeSeen = @{}
$vertices = [System.Collections.Generic.List[object]]::new()
$nx = [int][math]::Ceiling($bw / $GridStep) + 1
$ny = [int][math]::Ceiling($bh / $GridStep) + 1

for ($j = 0; $j -lt $ny; $j++) {
    $y = [math]::Round([double]$j * $GridStep, 9)
    if ($y -gt $bh) { continue }
    for ($i = 0; $i -lt $nx; $i++) {
        $x = [math]::Round([double]$i * $GridStep, 9)
        if ($x -gt $bw) { continue }
        $ok = Test-WalkablePoint -x $x -y $y -bx0 $outer.x0 -by0 $outer.y0 -bx1 $outer.x1 -by1 $outer.y1 `
            -cx0 $court.x0 -cy0 $court.y0 -cx1 $court.x1 -cy1 $court.y1 -RoomAabbs $roomAabbs
        if (-not $ok) { continue }
        $key = "$i,$j"
        $vid = $vertices.Count
        $idxMap[$key] = $vid
        $vertices.Add(@($x, $y, $elev))
    }
}

$faces = [System.Collections.Generic.List[object]]::new()
$edges = [System.Collections.Generic.List[object]]::new()

function Add-Edge([int]$a, [int]$b) {
    if ($a -eq $b) { return }
    $lo = [math]::Min($a, $b); $hi = [math]::Max($a, $b)
    $k = "$lo,$hi"
    if ($script:EdgeSeen.ContainsKey($k)) { return }
    $script:EdgeSeen[$k] = $true
    $edges.Add(@($lo, $hi))
}

for ($j = 0; $j -lt $ny - 1; $j++) {
    for ($i = 0; $i -lt $nx - 1; $i++) {
        $k00 = "$i,$j"
        $k10 = "$($i+1),$j"
        $k11 = "$($i+1),$($j+1)"
        $k01 = "$i,$($j+1)"
        if (-not $idxMap.ContainsKey($k00)) { continue }
        if (-not $idxMap.ContainsKey($k10)) { continue }
        if (-not $idxMap.ContainsKey($k11)) { continue }
        if (-not $idxMap.ContainsKey($k01)) { continue }
        $v00 = $idxMap[$k00]; $v10 = $idxMap[$k10]; $v11 = $idxMap[$k11]; $v01 = $idxMap[$k01]
        $faces.Add(@($v00, $v10, $v11))
        $faces.Add(@($v00, $v11, $v01))
        Add-Edge $v00 $v10
        Add-Edge $v10 $v11
        Add-Edge $v11 $v01
        Add-Edge $v01 $v00
        # Diagonals of each square (8-connectivity for routing)
        Add-Edge $v00 $v11
        Add-Edge $v10 $v01
    }
}

# Portal -> nearest walkable grid vertex
$portals = [System.Collections.Generic.List[object]]::new()
foreach ($room in $floor.rooms) {
    $px = [double]$room.portal_m[0]
    $py = [double]$room.portal_m[1]
    $bestIdx = -1
    $bestD2 = [double]::PositiveInfinity
    for ($vi = 0; $vi -lt $vertices.Count; $vi++) {
        $vx = [double]$vertices[$vi][0]
        $vy = [double]$vertices[$vi][1]
        $dx = $vx - $px; $dy = $vy - $py
        $d2 = $dx * $dx + $dy * $dy
        if ($d2 -lt $bestD2) { $bestD2 = $d2; $bestIdx = $vi }
    }
    $portals.Add([ordered]@{
        roomId               = $room.id
        position_m           = @($px, $py, $elev)
        nearestVertexIndex   = $bestIdx
        nearestDistance_m    = [math]::Round([math]::Sqrt($bestD2), 6)
    })
}

# Each pair of triangles is one quad of area GridStep^2; two tris per quad => faces.Count/2 quads
$quadCount = [int]($faces.Count / 2)
$areaApprox2 = [double]$quadCount * $GridStep * $GridStep

$outObj = [ordered]@{
    schemaVersion = "1.0"
    description   = "Regular grid mesh on walkable corridor (building minus courtyard interior minus room interiors). Graph includes axis-aligned edges plus both diagonals of each walkable square (8-connectivity). Portals snap to nearest grid node for routing."
    sourceLayout  = "ExampleSchoolLayout.json"
    floorId       = $floor.id
    units         = @{ length = "meters" }
    gridStep_m    = $GridStep
    building      = @{
        outerSize_m = @($bw, $bh)
        name        = $building.name
    }
    walkableAreaApprox_m2 = [math]::Round($areaApprox2, 3)
    vertexCount   = $vertices.Count
    triangleCount = $faces.Count
    edgeCount     = $edges.Count
    vertices      = @([object[]]$vertices.ToArray())
    faces         = @([object[]]$faces.ToArray())
    graph         = @{
        type        = "grid_8neighbor"
        edges       = @([object[]]$edges.ToArray())
        portalLinks = @($portals.ToArray())
    }
}

$dir = Split-Path -Parent $outPath
if (-not (Test-Path -LiteralPath $dir)) { New-Item -ItemType Directory -Path $dir | Out-Null }

$json = $outObj | ConvertTo-Json -Depth 12
Set-Content -LiteralPath $outPath -Value $json -Encoding utf8
Write-Host "Wrote $outPath - vertices $($vertices.Count), triangles $($faces.Count), edges $($edges.Count), grid step $GridStep m"
