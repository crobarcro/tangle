// SPDX-License-Identifier: MIT
// Build from the source root with
// c++ -std=c++17 -O2 -DTANGLE_AS_LIBRARY tests/record_precision.cpp tangle.cpp float256.cpp -o record_precision
#include "../tangle_mesh.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

// A straight-sided sector with its radial sides matched by rotation.
// Rounding world coordinates separately breaks this relation.
static void checkSector(double cx)
{
    const double pi = std::acos(-1.);
    const double c = std::cos(pi/18), s = std::sin(pi/18);
    const double a = 0.057833333333333334, b = 0.07123456789123456;
    FemProblem p;
    p.boundaries = {{"seam", 4}};
    p.nodes = {{cx+a,0.}, {cx+b,0.}, {cx+a*c,a*s}, {cx+b*c,b*s}};
    p.segments = {{0,1,0.002,1}, {2,3,0.002,1}, {0,2,-1.}, {1,3,-1.}};
    const double d = 0.003123456789012345;
    p.labels = {{cx+0.064,0.004,1,d}};
    Mesh mesh;
    if (tangle_mesh_fem(p, MeshOptions{}, mesh) != TANGLE_OK || mesh.triangles.empty())
        throw std::runtime_error("sector meshing failed");
    for (const auto &input : p.nodes) {
        if (std::none_of(mesh.vertices.begin(), mesh.vertices.end(), [&](const Point &v) {
                return std::hypot(v.x-input.x, v.y-input.y) <= 1.e-14;
            }))
            throw std::runtime_error("record vertex moved");
    }
    if (mesh.regions.size()!=1 || std::abs(mesh.regions.front().max_area - pi*d*d/4.) > 1.e-18)
        throw std::runtime_error("region size lost precision");
    if (mesh.boundary_matches.size() != 1)
        throw std::runtime_error("lost rotational match");
    const auto &match = mesh.boundary_matches.front();
    if (match.nodes_a.size() < 3 || match.nodes_a.size() != match.nodes_b.size())
        throw std::runtime_error("invalid seam subdivisions");
    for (std::size_t i=0; i<match.nodes_a.size(); ++i) {
        const auto &u = mesh.vertices.at(match.nodes_a[i]);
        const auto &v = mesh.vertices.at(match.nodes_b[i]);
        const auto &lead = u.y < v.y ? u : v;
        const auto &trail = u.y < v.y ? v : u;
        const double r = lead.x - cx;
        if (std::hypot(cx+r*c-trail.x, r*s-trail.y) > 1.e-14)
            throw std::runtime_error("inconsistent seam coordinates");
    }
}

int main()
{
    try {
        checkSector(0.);
        checkSector(0.5);
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
