#requires -Version 5.1
<#
.SYNOPSIS
  Time-sample student positions along shortest paths on walkable_mesh_L1 (see simulate_transitions.py).

  Leg k (k=1..7): CSV "Transition k" -> "Transition k+1". One polyline + samples per unique room pair; students use odKey only.
#>
[CmdletBinding()]
param(
    [string]$MeshPath = "",
    [string]$SchedulePath = "",
    [string]$OutPath = "",
    [double]$Speed = 0.5
)

$ErrorActionPreference = "Stop"
$Root = Split-Path $PSScriptRoot -Parent
if (-not $MeshPath) { $MeshPath = Join-Path $Root "data\walkable_mesh_L1.json" }
if (-not $SchedulePath) { $SchedulePath = Join-Path $Root "TestSchedule.csv" }
if (-not $OutPath) { $OutPath = Join-Path $Root "data\transition_positions.json" }

function Get-Dist2D {
    param($A, $B)
    $dx = [double]$B[0] - [double]$A[0]; $dy = [double]$B[1] - [double]$A[1]
    return [math]::Sqrt($dx * $dx + $dy * $dy)
}

class MinHeap {
    [System.Collections.ArrayList] $Items = [System.Collections.ArrayList]::new()

    [void] Push([double]$Priority, [int]$Value) {
        $null = $this.Items.Add(@($Priority, $Value))
        $i = $this.Items.Count - 1
        while ($i -gt 0) {
            $p = [int][math]::Floor(($i - 1) / 2)
            if ($this.Items[$p][0] -le $this.Items[$i][0]) { break }
            $t = $this.Items[$p]; $this.Items[$p] = $this.Items[$i]; $this.Items[$i] = $t
            $i = $p
        }
    }

    [bool] IsEmpty() { return $this.Items.Count -eq 0 }

    [object[]] Pop() {
        $n = $this.Items.Count
        if ($n -eq 0) { throw "empty heap" }
        $top = $this.Items[0]
        if ($n -eq 1) {
            $null = $this.Items.RemoveAt(0)
            return $top
        }
        $this.Items[0] = $this.Items[$n - 1]
        $null = $this.Items.RemoveAt($n - 1)
        $i = 0
        while ($true) {
            $l = 2 * $i + 1
            $r = 2 * $i + 2
            $sm = $i
            if ($l -lt $this.Items.Count -and $this.Items[$l][0] -lt $this.Items[$sm][0]) { $sm = $l }
            if ($r -lt $this.Items.Count -and $this.Items[$r][0] -lt $this.Items[$sm][0]) { $sm = $r }
            if ($sm -eq $i) { break }
            $t = $this.Items[$sm]; $this.Items[$sm] = $this.Items[$i]; $this.Items[$i] = $t
            $i = $sm
        }
        return $top
    }
}

function Build-Adjacency {
    param([object[]]$Vertices, [object[]]$Edges)
    $adj = @{}
    $n = $Vertices.Count
    foreach ($e in $Edges) {
        $u = [int]$e[0]; $v = [int]$e[1]
        if ($u -ge $n -or $v -ge $n) { continue }
        $a = @([double]$Vertices[$u][0], [double]$Vertices[$u][1], [double]($Vertices[$u][2]))
        $b = @([double]$Vertices[$v][0], [double]$Vertices[$v][1], [double]($Vertices[$v][2]))
        $w = Get-Dist2D $a $b
        if (-not $adj.ContainsKey($u)) { $adj[$u] = [System.Collections.ArrayList]::new() }
        if (-not $adj.ContainsKey($v)) { $adj[$v] = [System.Collections.ArrayList]::new() }
        $null = $adj[$u].Add(@($v, $w))
        $null = $adj[$v].Add(@($u, $w))
    }
    return $adj
}

function Invoke-Dijkstra {
    param(
        [hashtable]$Adj,
        [int]$Start,
        [int]$Goal
    )
    if ($Start -eq $Goal) {
        return @{ Path = ,$Start; Length = 0.0 }
    }
    $dist = @{}
    $parent = @{}
    $inf = [double]::PositiveInfinity
    $dist[$Start] = 0.0
    $heap = [MinHeap]::new()
    $heap.Push(0.0, $Start)
    while (-not $heap.IsEmpty()) {
        $cur = $heap.Pop()
        $d = $cur[0]; $u = [int]$cur[1]
        if ($d -gt $(if ($dist.ContainsKey($u)) { $dist[$u] } else { $inf })) { continue }
        if ($u -eq $Goal) {
            $path = [System.Collections.ArrayList]::new()
            $x = $Goal
            while ($true) {
                $null = $path.Add($x)
                if ($x -eq $Start) { break }
                $x = $parent[$x]
            }
            [array]::Reverse($path)
            return @{ Path = [int[]]$path.ToArray(); Length = $d }
        }
        foreach ($edge in $Adj[$u]) {
            $v = [int]$edge[0]; $w = [double]$edge[1]
            $nd = $d + $w
            $old = if ($dist.ContainsKey($v)) { $dist[$v] } else { $inf }
            if ($nd -lt $old) {
                $dist[$v] = $nd
                $parent[$v] = $u
                $heap.Push($nd, $v)
            }
        }
    }
    return $null
}

function Get-PositionAlongPath {
    param(
        [object[]]$Vertices,
        $Path,
        [double]$DistanceM
    )
    if ($Path.Count -eq 0) { return @(0.0, 0.0, 0.0) }
    if ($Path.Count -eq 1 -or $DistanceM -le 0) {
        $p = $Vertices[$Path[0]]
        $z = if ($p.Count -gt 2) { [double]$p[2] } else { 0.0 }
        return @([double]$p[0], [double]$p[1], $z)
    }
    $rem = $DistanceM
    for ($i = 0; $i -lt $Path.Count - 1; $i++) {
        $a = $Vertices[$Path[$i]]; $b = $Vertices[$Path[$i + 1]]
        $ax = [double]$a[0]; $ay = [double]$a[1]; $az = if ($a.Count -gt 2) { [double]$a[2] } else { 0.0 }
        $bx = [double]$b[0]; $by = [double]$b[1]; $bz = if ($b.Count -gt 2) { [double]$b[2] } else { 0.0 }
        $seg = [math]::Sqrt(($bx - $ax) * ($bx - $ax) + ($by - $ay) * ($by - $ay))
        if ($seg -lt 1e-15) { continue }
        if ($rem -le $seg + 1e-9) {
            $t = $rem / $seg
            return @(
                $ax + $t * ($bx - $ax),
                $ay + $t * ($by - $ay),
                $az + $t * ($bz - $az)
            )
        }
        $rem -= $seg
    }
    $p = $Vertices[$Path[$Path.Count - 1]]
    $zz = if ($p.Count -gt 2) { [double]$p[2] } else { 0.0 }
    return @([double]$p[0], [double]$p[1], $zz)
}

function Get-LegSamples {
    param(
        [object[]]$Vertices,
        $Path,
        [double]$Speed
    )
    foreach ($pi in @($Path)) {
        if ($null -eq $pi) { throw "Null entry in path" }
        if ($pi -lt 0 -or $pi -ge $Vertices.Count) {
            throw "Invalid path vertex index $pi (vertexCount=$($Vertices.Count))"
        }
    }
    $samples = [System.Collections.ArrayList]::new()
    if ($Path.Count -eq 1) {
        $p = $Vertices[$Path[0]]
        $zz = if ($p.Count -gt 2) { [double]$p[2] } else { 0.0 }
        $null = $samples.Add(@{
            t_s = 0
            x_m = [double]$p[0]; y_m = [double]$p[1]; z_m = $zz
        })
        return ,$samples.ToArray()
    }
    $total = 0.0
    for ($i = 0; $i -lt $Path.Count - 1; $i++) {
        $a = $Vertices[$Path[$i]]; $b = $Vertices[$Path[$i + 1]]
        $total += Get-Dist2D @(@([double]$a[0], [double]$a[1], 0), @([double]$b[0], [double]$b[1], 0))
    }
    $t = 0
    while ($true) {
        $along = [math]::Min($Speed * $t, $total)
        $pos = Get-PositionAlongPath -Vertices $Vertices -Path $Path -DistanceM $along
        $null = $samples.Add(@{
            t_s = $t
            x_m = $pos[0]; y_m = $pos[1]; z_m = $pos[2]
        })
        if ($along -ge $total - 1e-9) { break }
        $t++
    }
    return ,$samples.ToArray()
}

Write-Host "Loading mesh: $MeshPath"
$mesh = Get-Content -Raw -LiteralPath $MeshPath | ConvertFrom-Json
$vertices = @($mesh.vertices)
$edges = @($mesh.graph.edges)
$portalLinks = @($mesh.graph.portalLinks)

$roomToVertex = @{}
foreach ($pl in $portalLinks) {
    $roomToVertex[[int]$pl.roomId] = [int]$pl.nearestVertexIndex
}

$adj = Build-Adjacency -Vertices $vertices -Edges $edges

$schedule = Import-Csv -LiteralPath $SchedulePath
if ($null -eq $schedule) { throw "Import-Csv returned null for $SchedulePath" }

# Unique (fromRoom, toRoom) across all transition legs.
$pairSet = New-Object System.Collections.Generic.HashSet[string]
for ($legIndex = 1; $legIndex -le 7; $legIndex++) {
    $colFrom = "Transition $legIndex"
    $colTo = "Transition $($legIndex + 1)"
    foreach ($row in $schedule) {
        try {
            $rf = [int]$row.$colFrom
            $rt = [int]$row.$colTo
            $null = $pairSet.Add("${rf}_${rt}")
        } catch { }
    }
}

$roomPairPolylines = @{}
$sortedPairs = @($pairSet | Sort-Object)
foreach ($od in $sortedPairs) {
    $parts = $od -split '_', 2
    $rFrom = [int]$parts[0]; $rTo = [int]$parts[1]
    if (-not $roomToVertex.ContainsKey($rFrom) -or -not $roomToVertex.ContainsKey($rTo)) {
        $roomPairPolylines[$od] = @{
            error = "unknown room id for portal"
            fromRoom = $rFrom; toRoom = $rTo
        }
        continue
    }
    $va = $roomToVertex[$rFrom]; $vb = $roomToVertex[$rTo]
    $cached = Invoke-Dijkstra -Adj $adj -Start $va -Goal $vb
    if ($null -eq $cached) {
        $roomPairPolylines[$od] = @{
            error = "no path in graph"
            fromRoom = $rFrom; toRoom = $rTo
            startVertexIndex = $va; endVertexIndex = $vb
        }
        continue
    }
    $path = $cached.Path
    $pathLen = $cached.Length
    $samples = Get-LegSamples -Vertices $vertices -Path $path -Speed $Speed
    $roomPairPolylines[$od] = @{
        fromRoom = $rFrom
        toRoom = $rTo
        startVertexIndex = $va
        endVertexIndex = $vb
        pathLength_m = [math]::Round($pathLen, 6)
        pathVertexIndices = $path
        samples = $samples
    }
}

$legsOut = [System.Collections.ArrayList]::new()
for ($legIndex = 1; $legIndex -le 7; $legIndex++) {
    $colFrom = "Transition $legIndex"
    $colTo = "Transition $($legIndex + 1)"
    $perStudent = @{}
    foreach ($row in $schedule) {
        $sid = $row.StudentID.Trim()
        if (-not $sid) { continue }
        try {
            $rFrom = [int]$row.$colFrom
            $rTo = [int]$row.$colTo
        } catch {
            $perStudent[$sid] = @{ error = "bad schedule row: $($_.Exception.Message)" }
            continue
        }
        $odKey = "${rFrom}_${rTo}"
        $perStudent[$sid] = @{
            fromRoom = $rFrom
            toRoom = $rTo
            odKey = $odKey
        }
    }
    $null = $legsOut.Add(@{
        legIndex = $legIndex
        label = "Transition_${legIndex}_to_$($legIndex + 1)"
        fromColumn = $colFrom
        toColumn = $colTo
        students = $perStudent
    })
}

$outDoc = @{
    schemaVersion = "1.1"
    description = "One shortest-path polyline and time samples per origin-destination room pair; students reference odKey only."
    scheduleLegConvention = 'For legIndex k in 1..7: origin = room in CSV column "Transition k", destination = room in column "Transition k+1".'
    routingModel = "one_shortest_path_per_room_pair"
    speed_m_s = $Speed
    sampleInterval_s = 1
    meshPath = $MeshPath
    schedulePath = $SchedulePath
    roomPairPolylines = $roomPairPolylines
    legs = $legsOut.ToArray()
}

$dir = Split-Path $OutPath -Parent
if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Path $dir | Out-Null }
$json = $outDoc | ConvertTo-Json -Depth 25 -Compress:$false
Set-Content -LiteralPath $OutPath -Value $json -Encoding UTF8
Write-Host "Wrote $OutPath"
