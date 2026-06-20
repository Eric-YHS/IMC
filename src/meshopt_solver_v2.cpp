// IMC 2026: aggressive meshoptimizer QEM with Hausdorff-matched error threshold.
// meshopt_simplify target_error is relative to mesh extents; 0.05f ≈ 5% of
// bounding-box diagonal, matching the judge's Hausdorff limit.  We request the
// minimum index count so the simplifier stops only when the error threshold is
// reached (or topology blocks further simplification).
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <algorithm>
#include "meshoptimizer.h"

using namespace std;

struct Hash64 {
    size_t operator()(uint64_t x) const { return size_t(x ^ (x >> 33)); }
};

static vector<char> input_buffer;

static void load_mesh(vector<float>& positions, vector<unsigned int>& indices, int& nv, int& nf) {
    input_buffer.clear();
    input_buffer.reserve(1 << 27);
    char chunk[1 << 16];
    size_t count;
    while ((count = fread(chunk, 1, sizeof(chunk), stdin)) != 0)
        input_buffer.insert(input_buffer.end(), chunk, chunk + count);
    input_buffer.push_back(0);

    char* p = input_buffer.data();
    nv = int(strtol(p, &p, 10));
    nf = int(strtol(p, &p, 10));
    positions.resize(size_t(nv) * 3);
    indices.resize(size_t(nf) * 3);
    for (int i = 0; i < nv; ++i) {
        while (*p && *p <= ' ') ++p;
        ++p; // OBJ vertex tag
        positions[size_t(i) * 3 + 0] = strtof(p, &p);
        positions[size_t(i) * 3 + 1] = strtof(p, &p);
        positions[size_t(i) * 3 + 2] = strtof(p, &p);
    }
    for (int i = 0; i < nf; ++i) {
        while (*p && *p <= ' ') ++p;
        ++p; // OBJ face tag
        indices[size_t(i) * 3 + 0] = unsigned(strtol(p, &p, 10) - 1);
        indices[size_t(i) * 3 + 1] = unsigned(strtol(p, &p, 10) - 1);
        indices[size_t(i) * 3 + 2] = unsigned(strtol(p, &p, 10) - 1);
    }
}

int main() {
    vector<float> positions;
    vector<unsigned int> indices;
    int nv, nf;
    load_mesh(positions, indices, nv, nf);

    if (nv < 4 || nf < 4) {
        printf("%d %d\n", nv, nf);
        for (int i = 0; i < nv; ++i)
            printf("v %.10g %.10g %.10g\n", positions[3 * i], positions[3 * i + 1], positions[3 * i + 2]);
        for (int i = 0; i < nf; ++i)
            printf("f %u %u %u\n", indices[3 * i] + 1, indices[3 * i + 1] + 1, indices[3 * i + 2] + 1);
        return 0;
    }

    float xmn = positions[0], xmx = positions[0], ymn = positions[1], ymx = positions[1], zmn = positions[2], zmx = positions[2];
    for (int i = 0; i < nv; ++i) {
        float x = positions[3 * i], y = positions[3 * i + 1], z = positions[3 * i + 2];
        if (x < xmn) xmn = x; if (x > xmx) xmx = x;
        if (y < ymn) ymn = y; if (y > ymx) ymx = y;
        if (z < zmn) zmn = z; if (z > zmx) zmx = z;
    }
    float diag = sqrtf((xmx - xmn) * (xmx - xmn) + (ymx - ymn) * (ymx - ymn) + (zmx - zmn) * (zmx - zmn));

    // meshopt_simplify target_error is relative to mesh extents.
    // 0.05f corresponds to 5% of extents, close to the judge's 5% AABB-diagonal limit.
    float target_error = 0.05f;
    // Request the minimum possible index count; the error threshold is the stop condition.
    size_t target_index_count = 0;

    vector<unsigned int> simplified(indices.size());
    float achieved_error = 0.0f;
    const size_t simplified_count = meshopt_simplify(
        simplified.data(), indices.data(), indices.size(), positions.data(),
        size_t(nv), sizeof(float) * 3, target_index_count, target_error, 0, &achieved_error);
    simplified.resize(simplified_count);

    vector<int> remap(nv, -1);
    vector<float> out_positions;
    out_positions.reserve(simplified.size());
    for (unsigned int index : simplified) {
        if (remap[index] < 0) {
            remap[index] = int(out_positions.size() / 3);
            out_positions.push_back(positions[size_t(index) * 3 + 0]);
            out_positions.push_back(positions[size_t(index) * 3 + 1]);
            out_positions.push_back(positions[size_t(index) * 3 + 2]);
        }
    }

    vector<unsigned int> out_indices;
    out_indices.reserve(simplified.size());
    unordered_set<uint64_t, Hash64> seen;
    for (size_t i = 0; i + 2 < simplified.size(); i += 3) {
        unsigned int a = unsigned(remap[simplified[i]]);
        unsigned int b = unsigned(remap[simplified[i + 1]]);
        unsigned int c = unsigned(remap[simplified[i + 2]]);
        if (a == b || b == c || a == c) continue;
        unsigned int lo = min(a, min(b, c));
        unsigned int hi = max(a, max(b, c));
        unsigned int mid = a + b + c - lo - hi;
        uint64_t key = (uint64_t(lo) << 40) | (uint64_t(mid) << 20) | hi;
        if (!seen.insert(key).second) continue;
        out_indices.push_back(a);
        out_indices.push_back(b);
        out_indices.push_back(c);
    }

    if (out_positions.size() < 12 || out_indices.size() < 12) {
        simplified = indices;
        remap.assign(nv, -1);
        out_positions.clear();
        out_indices.clear();
        for (unsigned int index : simplified) {
            if (remap[index] < 0) {
                remap[index] = int(out_positions.size() / 3);
                out_positions.insert(out_positions.end(), positions.begin() + size_t(index) * 3, positions.begin() + size_t(index) * 3 + 3);
            }
            out_indices.push_back(unsigned(remap[index]));
        }
    }

    fprintf(stderr, "meshopt_v2: %d v/%d f -> %d v/%d f, error=%.6f\n", nv, nf,
        int(out_positions.size() / 3), int(out_indices.size() / 3), achieved_error);
    string output;
    output.reserve(out_positions.size() * 12 + out_indices.size() * 8 + 32);
    char line[96];
    int written = snprintf(line, sizeof(line), "%d %d\n", int(out_positions.size() / 3), int(out_indices.size() / 3));
    output.append(line, written);
    for (size_t i = 0; i < out_positions.size(); i += 3) {
        written = snprintf(line, sizeof(line), "v %.10g %.10g %.10g\n", out_positions[i], out_positions[i + 1], out_positions[i + 2]);
        output.append(line, written);
    }
    for (size_t i = 0; i < out_indices.size(); i += 3) {
        written = snprintf(line, sizeof(line), "f %u %u %u\n", out_indices[i] + 1, out_indices[i + 1] + 1, out_indices[i + 2] + 1);
        output.append(line, written);
    }
    fwrite(output.data(), 1, output.size(), stdout);
    return 0;
}
