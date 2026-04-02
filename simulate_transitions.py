"""
Build walkable_mesh_L1 paths with wall clearance: one polyline + 1 Hz samples per OD room pair.

Routing rules (meters):
  - First step from origin portal: next vertex must be >= 1 m from the origin room boundary.
  - Elsewhere: vertices must be >= 1 m from any classroom wall, OR within 2 m of the destination
    portal (so the path can approach the goal portal).
  - Start/end portal vertices are always allowed.

Schedule convention (output JSON):
  Leg k (k=1..7): room in column "Transition k" -> room in column "Transition k+1".
"""
from __future__ import annotations

import argparse
import csv
import heapq
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

WALL_CLEARANCE_M = 1.0
DEST_APPROACH_RADIUS_M = 2.0


def read_json(path: Path) -> dict:
    with path.open(encoding="utf-8-sig") as f:
        return json.load(f)


def load_mesh(path: Path) -> dict:
    return read_json(path)


def build_adjacency(
    vertices: List[List[float]], edges: List[List[int]]
) -> Tuple[Dict[int, List[Tuple[int, float]]], List[List[float]]]:
    """Undirected graph; weight = Euclidean edge length in meters."""
    adj: Dict[int, List[Tuple[int, float]]] = {}
    n = len(vertices)

    def dist(i: int, j: int) -> float:
        a, b = vertices[i], vertices[j]
        return math.hypot(a[0] - b[0], a[1] - b[1])

    for u, v in edges:
        if u >= n or v >= n:
            continue
        w = dist(u, v)
        adj.setdefault(u, []).append((v, w))
        adj.setdefault(v, []).append((u, w))
    return adj, vertices


def dijkstra(
    adj: Dict[int, List[Tuple[int, float]]],
    start: int,
    goal: int,
) -> Optional[Tuple[List[int], float]]:
    if start == goal:
        return [start], 0.0
    dist_map: Dict[int, float] = {start: 0.0}
    parent: Dict[int, int] = {}
    pq: List[Tuple[float, int]] = [(0.0, start)]
    while pq:
        d, u = heapq.heappop(pq)
        if d > dist_map.get(u, float("inf")):
            continue
        if u == goal:
            path: List[int] = []
            cur = goal
            while True:
                path.append(cur)
                if cur == start:
                    break
                cur = parent[cur]
            path.reverse()
            return path, d
        for v, w in adj.get(u, []):
            nd = d + w
            if nd < dist_map.get(v, float("inf")):
                dist_map[v] = nd
                parent[v] = u
                heapq.heappush(pq, (nd, v))
    return None


def dist_point_to_segment_2d(
    px: float, py: float, ax: float, ay: float, bx: float, by: float
) -> float:
    abx = bx - ax
    aby = by - ay
    apx = px - ax
    apy = py - ay
    ab2 = abx * abx + aby * aby
    if ab2 < 1e-20:
        return math.hypot(px - ax, py - ay)
    t = max(0.0, min(1.0, (apx * abx + apy * aby) / ab2))
    qx = ax + t * abx
    qy = ay + t * aby
    return math.hypot(px - qx, py - qy)


def boundary_to_segments(boundary_m: Sequence[Sequence[float]]) -> List[Tuple[float, float, float, float]]:
    segs: List[Tuple[float, float, float, float]] = []
    for i in range(len(boundary_m) - 1):
        a = boundary_m[i]
        b = boundary_m[i + 1]
        segs.append((float(a[0]), float(a[1]), float(b[0]), float(b[1])))
    return segs


def min_dist_to_segments(px: float, py: float, segments: List[Tuple[float, float, float, float]]) -> float:
    if not segments:
        return float("inf")
    return min(dist_point_to_segment_2d(px, py, *s) for s in segments)


def precompute_vertex_min_wall_distance(
    vertices: List[List[float]],
    all_segments: List[Tuple[float, float, float, float]],
) -> List[float]:
    out: List[float] = []
    for i in range(len(vertices)):
        vx = float(vertices[i][0])
        vy = float(vertices[i][1])
        out.append(min_dist_to_segments(vx, vy, all_segments))
    return out


def precompute_near_dest_mask(
    vertices: List[List[float]],
    dest_px: float,
    dest_py: float,
    radius: float,
) -> List[bool]:
    r2 = radius * radius
    out: List[bool] = []
    for i in range(len(vertices)):
        vx = float(vertices[i][0])
        vy = float(vertices[i][1])
        dx = vx - dest_px
        dy = vy - dest_py
        out.append(dx * dx + dy * dy <= r2 + 1e-9)
    return out


def precompute_origin_wall_distance(
    vertices: List[List[float]],
    origin_segments: List[Tuple[float, float, float, float]],
) -> List[float]:
    out: List[float] = []
    for i in range(len(vertices)):
        vx = float(vertices[i][0])
        vy = float(vertices[i][1])
        out.append(min_dist_to_segments(vx, vy, origin_segments))
    return out


def can_visit_vertex(
    v: int,
    start: int,
    goal: int,
    d_all: List[float],
    near_dest: List[bool],
) -> bool:
    if v == start or v == goal:
        return True
    if near_dest[v]:
        return True
    return d_all[v] >= WALL_CLEARANCE_M - 1e-6


def dijkstra_wall_constrained(
    adj: Dict[int, List[Tuple[int, float]]],
    start: int,
    goal: int,
    d_all: List[float],
    near_dest: List[bool],
    d_origin_wall: List[float],
) -> Optional[Tuple[List[int], float]]:
    """Shortest path; first step from start must be >= 1 m from origin room wall (unless direct to goal)."""
    if start == goal:
        return [start], 0.0
    dist_map: Dict[int, float] = {start: 0.0}
    parent: Dict[int, int] = {}
    pq: List[Tuple[float, int]] = [(0.0, start)]
    n = len(d_all)

    while pq:
        d, u = heapq.heappop(pq)
        if d > dist_map.get(u, float("inf")):
            continue
        if u == goal:
            path: List[int] = []
            cur = goal
            while True:
                path.append(cur)
                if cur == start:
                    break
                cur = parent[cur]
            path.reverse()
            return path, d
        for v, w in adj.get(u, []):
            if v < 0 or v >= n:
                continue
            if not can_visit_vertex(v, start, goal, d_all, near_dest):
                continue
            if not can_visit_vertex(u, start, goal, d_all, near_dest):
                continue
            if u == start and v != goal:
                if d_origin_wall[v] < WALL_CLEARANCE_M - 1e-6:
                    continue
            nd = d + w
            if nd < dist_map.get(v, float("inf")):
                dist_map[v] = nd
                parent[v] = u
                heapq.heappush(pq, (nd, v))
    return None


def position_along_path(
    vertices: List[List[float]], path: List[int], distance_m: float
) -> Tuple[float, float, float]:
    """Polyline distance from start of path; clamp to end."""
    if not path:
        return 0.0, 0.0, 0.0
    if len(path) == 1 or distance_m <= 0:
        p = vertices[path[0]]
        return float(p[0]), float(p[1]), float(p[2]) if len(p) > 2 else 0.0

    remaining = distance_m
    for i in range(len(path) - 1):
        a = vertices[path[i]]
        b = vertices[path[i + 1]]
        seg = math.hypot(b[0] - a[0], b[1] - a[1])
        if seg < 1e-15:
            continue
        if remaining <= seg + 1e-9:
            t = remaining / seg
            x = a[0] + t * (b[0] - a[0])
            y = a[1] + t * (b[1] - a[1])
            z = (a[2] if len(a) > 2 else 0.0) + t * (
                (b[2] if len(b) > 2 else 0.0) - (a[2] if len(a) > 2 else 0.0)
            )
            return float(x), float(y), float(z)
        remaining -= seg
    p = vertices[path[-1]]
    return float(p[0]), float(p[1]), float(p[2]) if len(p) > 2 else 0.0


def sample_leg(
    vertices: List[List[float]],
    path: List[int],
    speed_m_s: float,
) -> List[Dict[str, Any]]:
    """Samples at t = 0, 1, 2, ... until arrival (inclusive)."""
    if len(path) == 1:
        p = vertices[path[0]]
        z = float(p[2]) if len(p) > 2 else 0.0
        return [{"t_s": 0, "x_m": float(p[0]), "y_m": float(p[1]), "z_m": z}]

    total = 0.0
    for i in range(len(path) - 1):
        a = vertices[path[i]]
        b = vertices[path[i + 1]]
        total += math.hypot(b[0] - a[0], b[1] - a[1])

    samples: List[Dict[str, Any]] = []
    t = 0
    while True:
        dist_along = min(speed_m_s * t, total)
        x, y, z = position_along_path(vertices, path, dist_along)
        samples.append({"t_s": t, "x_m": x, "y_m": y, "z_m": z})
        if dist_along >= total - 1e-9:
            break
        t += 1
    return samples


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--mesh",
        type=Path,
        default=root / "data" / "walkable_mesh_L1.json",
    )
    ap.add_argument(
        "--schedule",
        type=Path,
        default=root / "TestSchedule.csv",
    )
    ap.add_argument(
        "--out",
        type=Path,
        default=root / "data" / "transition_positions.json",
    )
    ap.add_argument("--speed", type=float, default=0.5, help="m/s")
    ap.add_argument(
        "--layout",
        type=Path,
        default=Path(__file__).resolve().parents[1] / "ExampleSchoolLayout.json",
        help="Floor layout with room boundary_m (for wall clearance)",
    )
    args = ap.parse_args()

    mesh = load_mesh(args.mesh)
    verts = mesh["vertices"]
    edges = mesh["graph"]["edges"]
    portal_links = mesh["graph"]["portalLinks"]

    layout_path = args.layout
    if not layout_path.is_file():
        print(f"Layout not found at {layout_path}; wall-constrained routing disabled.", file=sys.stderr)
        rooms_by_id = {}
        all_wall_segments: List[Tuple[float, float, float, float]] = []
    else:
        layout_json = read_json(layout_path)
        floor0 = layout_json["floors"][0]
        rooms_by_id = {int(r["id"]): r for r in floor0["rooms"]}
        all_wall_segments = []
        for r in floor0["rooms"]:
            all_wall_segments.extend(boundary_to_segments(r["boundary_m"]))

    room_to_vertex: Dict[int, int] = {}
    room_to_portal_xy: Dict[int, Tuple[float, float]] = {}
    for pl in portal_links:
        rid = int(pl["roomId"])
        room_to_vertex[rid] = int(pl["nearestVertexIndex"])
        pm = pl["position_m"]
        room_to_portal_xy[rid] = (float(pm[0]), float(pm[1]))

    adj, vertices = build_adjacency(verts, edges)
    n_v = len(vertices)
    d_all_wall: List[float]
    if all_wall_segments:
        d_all_wall = precompute_vertex_min_wall_distance(vertices, all_wall_segments)
    else:
        d_all_wall = [1e9] * n_v

    schedule_rows: List[Dict[str, str]] = []
    with args.schedule.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            schedule_rows.append(row)

    # Unique origin–destination room pairs across all legs (one polyline + samples per pair).
    pairs: Set[Tuple[int, int]] = set()
    for leg_index in range(1, 8):
        col_from = f"Transition {leg_index}"
        col_to = f"Transition {leg_index + 1}"
        for row in schedule_rows:
            try:
                pairs.add((int(row[col_from]), int(row[col_to])))
            except (KeyError, ValueError, TypeError):
                continue

    def od_key(a: int, b: int) -> str:
        return f"{a}_{b}"

    room_pair_polylines: Dict[str, Any] = {}
    for r_from, r_to in sorted(pairs):
        key = od_key(r_from, r_to)
        if r_from not in room_to_vertex or r_to not in room_to_vertex:
            room_pair_polylines[key] = {
                "error": "unknown room id for portal",
                "fromRoom": r_from,
                "toRoom": r_to,
            }
            continue
        va = room_to_vertex[r_from]
        vb = room_to_vertex[r_to]
        result: Optional[Tuple[List[int], float]] = None
        used_constrained = False
        if all_wall_segments and r_from in rooms_by_id and r_to in room_to_portal_xy:
            ob = rooms_by_id[r_from]["boundary_m"]
            origin_segs = boundary_to_segments(ob)
            d_origin_wall = precompute_origin_wall_distance(vertices, origin_segs)
            dpx, dpy = room_to_portal_xy[r_to]
            near_dest = precompute_near_dest_mask(
                vertices, dpx, dpy, DEST_APPROACH_RADIUS_M
            )
            result = dijkstra_wall_constrained(
                adj, va, vb, d_all_wall, near_dest, d_origin_wall
            )
            if result is not None:
                used_constrained = True
        if result is None:
            result = dijkstra(adj, va, vb)
        if result is None:
            room_pair_polylines[key] = {
                "error": "no path in graph",
                "fromRoom": r_from,
                "toRoom": r_to,
                "startVertexIndex": va,
                "endVertexIndex": vb,
            }
            continue
        path, path_len_m = result
        samples = sample_leg(vertices, path, args.speed)
        entry: Dict[str, Any] = {
            "fromRoom": r_from,
            "toRoom": r_to,
            "startVertexIndex": va,
            "endVertexIndex": vb,
            "pathLength_m": round(path_len_m, 6),
            "pathVertexIndices": path,
            "samples": samples,
        }
        if all_wall_segments:
            entry["routing"] = {
                "wallClearance_m": WALL_CLEARANCE_M,
                "destApproachRadius_m": DEST_APPROACH_RADIUS_M,
                "usedConstrainedPath": used_constrained,
            }
        room_pair_polylines[key] = entry

    legs_out: List[Dict[str, Any]] = []
    for leg_index in range(1, 8):
        col_from = f"Transition {leg_index}"
        col_to = f"Transition {leg_index + 1}"
        per_student: Dict[str, Any] = {}
        for row in schedule_rows:
            sid = row.get("StudentID", "").strip()
            if not sid:
                continue
            try:
                r_from = int(row[col_from])
                r_to = int(row[col_to])
            except (KeyError, ValueError) as e:
                per_student[sid] = {"error": f"bad schedule row: {e}"}
                continue

            k = od_key(r_from, r_to)
            per_student[sid] = {
                "fromRoom": r_from,
                "toRoom": r_to,
                "odKey": k,
            }

        legs_out.append(
            {
                "legIndex": leg_index,
                "label": f"Transition_{leg_index}_to_{leg_index + 1}",
                "fromColumn": col_from,
                "toColumn": col_to,
                "students": per_student,
            }
        )

    out_doc: Dict[str, Any] = {
        "schemaVersion": "1.2",
        "description": (
            "Walkable grid paths per OD pair with >=1 m clearance from classroom walls except within "
            f"{DEST_APPROACH_RADIUS_M} m of the destination portal; first step from origin portal "
            f">= {WALL_CLEARANCE_M} m from origin room wall. Fallback: unconstrained shortest path if "
            "no constrained path exists. Students reference odKey; samples in roomPairPolylines."
        ),
        "scheduleLegConvention": (
            'For legIndex k in 1..7: origin = room in CSV column "Transition k", '
            'destination = room in column "Transition k+1". '
            "No simulated leg before Transition 1 (first period location is Transition 1 without inbound travel)."
        ),
        "routingModel": "one_shortest_path_per_room_pair_wall_clearance",
        "wallClearance_m": WALL_CLEARANCE_M,
        "destApproachRadius_m": DEST_APPROACH_RADIUS_M,
        "layoutPath": str(args.layout.as_posix()),
        "speed_m_s": args.speed,
        "sampleInterval_s": 1,
        "meshPath": str(args.mesh.as_posix()),
        "schedulePath": str(args.schedule.as_posix()),
        "roomPairPolylines": room_pair_polylines,
        "legs": legs_out,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", encoding="utf-8") as f:
        json.dump(out_doc, f, indent=2)

    print(f"Wrote {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
