"""
Optional Shapely/earcut path for an exact corridor polygon (not used by default in this repo).

The maintained generator is PowerShell: build_walkable_grid_mesh.ps1 — a regular grid on the
walkable annulus with 8-neighbor edges (axis + diagonals) and portal snaps (see data/walkable_mesh_L1.json).

Walkable region (this script) = building outer polygon minus courtyard minus room footprints.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from shapely.geometry import MultiPolygon, Polygon

try:
    import mapbox_earcut as earcut
except ImportError as e:
    print("Missing dependency: pip install -r requirements.txt", file=sys.stderr)
    raise e


def ring_to_coords(ring: list) -> list[tuple[float, float]]:
    """Drop closing duplicate if present."""
    if len(ring) >= 2 and ring[0] == ring[-1]:
        ring = ring[:-1]
    return [(float(p[0]), float(p[1])) for p in ring]


def polygon_from_boundary(b: list) -> Polygon:
    coords = ring_to_coords(b)
    return Polygon(coords)


def compute_walkable(floor: dict) -> Polygon | MultiPolygon:
    circ = floor["circulation"]
    outer = polygon_from_boundary(circ["outerBoundary_m"])
    courtyard = polygon_from_boundary(circ["courtyardBoundary_m"])

    walk = outer.difference(courtyard)
    for room in floor["rooms"]:
        walk = walk.difference(polygon_from_boundary(room["boundary_m"]))

    if walk.is_empty:
        raise RuntimeError("Walkable region is empty — check layout geometry.")

    if not walk.is_valid:
        walk = walk.buffer(0)

    return walk


def triangulate_shapely_poly(poly: Polygon) -> tuple[np.ndarray, np.ndarray]:
    """
    Returns (vertices Nx2 float64, faces Mx3 int) for one Shapely polygon with possible holes.
    """
    verts_list: list[list[float]] = []
    hole_starts: list[int] = []

    ext = list(poly.exterior.coords)
    if len(ext) >= 2 and ext[0] == ext[-1]:
        ext = ext[:-1]
    verts_list.extend([[float(x), float(y)] for x, y in ext])
    idx = len(verts_list)

    for interior in poly.interiors:
        hole_starts.append(idx)
        inter = list(interior.coords)
        if len(inter) >= 2 and inter[0] == inter[-1]:
            inter = inter[:-1]
        verts_list.extend([[float(x), float(y)] for x, y in inter])
        idx = len(verts_list)

    verts = np.asarray(verts_list, dtype=np.float64)
    if not hole_starts:
        holes = None
    else:
        holes = np.asarray(hole_starts, dtype=np.uint32)

    indices = earcut.triangulate_float64(verts, holes)
    faces = indices.reshape(-1, 3).astype(np.int64)
    return verts, faces


def process_walkable(walk: Polygon | MultiPolygon) -> tuple[np.ndarray, np.ndarray, list[dict]]:
    """Triangulate; return combined vertices, faces, and part metadata."""
    parts: list[Polygon] = []
    if isinstance(walk, Polygon):
        parts = [walk]
    else:
        parts = list(walk.geoms)

    all_verts: list[np.ndarray] = []
    all_faces: list[np.ndarray] = []
    meta: list[dict] = []
    offset = 0

    for i, p in enumerate(parts):
        if p.is_empty or p.area < 1e-9:
            continue
        v, f = triangulate_shapely_poly(p)
        all_verts.append(v)
        all_faces.append(f + offset)
        meta.append(
            {
                "partIndex": i,
                "area_m2": float(p.area),
                "vertexCount": int(len(v)),
                "triangleCount": int(len(f)),
            }
        )
        offset += len(v)

    if not all_verts:
        raise RuntimeError("No walkable polygon parts to triangulate.")

    vertices = np.vstack(all_verts)
    faces = np.vstack(all_faces)
    return vertices, faces, meta


def rings_for_json(walk: Polygon | MultiPolygon) -> list:
    """GeoJSON-style coordinates for visualization / debugging."""
    def poly_rings(p: Polygon) -> list:
        rings = [ring_to_coords(list(p.exterior.coords))]
        for inter in p.interiors:
            rings.append(ring_to_coords(list(inter.coords)))
        return rings

    if isinstance(walk, Polygon):
        return poly_rings(walk)
    out = []
    for p in walk.geoms:
        out.extend(poly_rings(p))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Build walkable corridor mesh from layout JSON.")
    parser.add_argument(
        "--layout",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "ExampleSchoolLayout.json",
        help="Path to ExampleSchoolLayout.json",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "data" / "walkable_mesh_L1.json",
        help="Output JSON path",
    )
    args = parser.parse_args()

    data = json.loads(args.layout.read_text(encoding="utf-8"))
    floor = data["floors"][0]
    building = data["building"]
    elev = float(floor.get("elevation_m", 0.0))

    walk = compute_walkable(floor)
    if isinstance(walk, MultiPolygon) and len(walk.geoms) > 1:
        print(
            f"Note: walkable region is a MultiPolygon ({len(walk.geoms)} parts); exporting all.",
            file=sys.stderr,
        )

    vertices_xy, faces, parts_meta = process_walkable(walk)
    z = np.full((len(vertices_xy), 1), elev, dtype=np.float64)
    vertices_xyz = np.hstack([vertices_xy, z])

    out_obj = {
        "schemaVersion": "1.0",
        "description": "Walkable corridor / annulus mesh: building minus courtyard minus all rooms.",
        "sourceLayout": args.layout.name,
        "floorId": floor["id"],
        "units": {"length": "meters"},
        "building": {
            "outerSize_m": building.get("outerSize_m"),
            "name": building.get("name"),
        },
        "walkableArea_m2": float(
            walk.area if isinstance(walk, Polygon) else sum(g.area for g in walk.geoms)
        ),
        "vertexCount": int(len(vertices_xyz)),
        "triangleCount": int(len(faces)),
        "parts": parts_meta,
        "vertices": vertices_xyz.tolist(),
        "faces": faces.tolist(),
        "polygon2d": {
            "type": "MultiPolygon" if isinstance(walk, MultiPolygon) else "Polygon",
            "rings_m": rings_for_json(walk),
        },
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out_obj, indent=2), encoding="utf-8")
    print(f"Wrote {args.out} ({len(faces)} triangles, {out_obj['walkableArea_m2']:.2f} m²)")


if __name__ == "__main__":
    main()
