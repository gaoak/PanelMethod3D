#include "meshPreprocess.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

namespace panel {

namespace {

struct Triangle {
    Vec3 a;
    Vec3 b;
    Vec3 c;
};

struct EdgeRecord {
    int count = 0;
    int firstPanel = -1;
    int secondPanel = -1;
    int firstDirection = 0;
    int secondDirection = 0;
};

Real solidAngle(const Vec3& a, const Vec3& b, const Vec3& c) {
    const Real lengthA = norm(a);
    const Real lengthB = norm(b);
    const Real lengthC = norm(c);
    const Real denominator = lengthA * lengthB * lengthC + dot(a, b) * lengthC +
                             dot(b, c) * lengthA + dot(c, a) * lengthB;
    const Real numerator = dot(a, cross(b, c));
    return Real(2) * std::atan2(numerator, denominator);
}

bool segmentIntersectsTriangle(const Vec3& origin, const Vec3& end, const Triangle& triangle,
                               bool& ambiguous) {
    const Vec3 direction = end - origin;
    const Vec3 edge1 = triangle.b - triangle.a;
    const Vec3 edge2 = triangle.c - triangle.a;
    const Vec3 pvec = cross(direction, edge2);
    const Real determinant = dot(edge1, pvec);
    const Real scale = norm(edge1) * norm(edge2) * norm(direction);
    if (scale <= Real(0) || std::abs(determinant) <= Real(1.0e-14) * scale) {
        return false;
    }
    const Real inverseDeterminant = Real(1) / determinant;
    const Vec3 tvec = origin - triangle.a;
    const Real u = dot(tvec, pvec) * inverseDeterminant;
    if (u < Real(-1.0e-12) || u > Real(1) + Real(1.0e-12)) {
        return false;
    }
    const Vec3 qvec = cross(tvec, edge1);
    const Real v = dot(direction, qvec) * inverseDeterminant;
    if (v < Real(-1.0e-12) || u + v > Real(1) + Real(1.0e-12)) {
        return false;
    }
    const Real t = dot(edge2, qvec) * inverseDeterminant;
    if (t <= Real(0) || t >= Real(1)) {
        return false;
    }
    const Real barycentricEpsilon = Real(1.0e-8);
    if (u < barycentricEpsilon || v < barycentricEpsilon || Real(1) - u - v < barycentricEpsilon) {
        ambiguous = true;
    }
    return true;
}

} // namespace

bool MeshPreprocessor::repairOrientation(const Vec3& exteriorPoint, std::string& error) {
    const int panelCountValue = panelCount();
    if (panelCountValue == 0) {
        error = "Mesh contains no surface panels";
        return false;
    }
    flipFlags.assign(static_cast<std::size_t>(panelCountValue), 0);
    componentCountValue = 0;
    flippedPanelCountValue = 0;

    std::unordered_map<std::uint64_t, EdgeRecord> edges;
    edges.reserve(static_cast<std::size_t>(panelCountValue) * 4);
    for (int panelIndex = 0; panelIndex < panelCountValue; ++panelIndex) {
        const SurfaceElement& element = surfaceElements[static_cast<std::size_t>(panelIndex)];
        const int numberOfNodes = static_cast<int>(element.nodeIds.size());
        for (int corner = 0; corner < numberOfNodes; ++corner) {
            const int firstNode = element.nodeIds[static_cast<std::size_t>(corner)];
            const int secondNode =
                element.nodeIds[static_cast<std::size_t>((corner + 1) % numberOfNodes)];
            const int low = std::min(firstNode, secondNode);
            const int high = std::max(firstNode, secondNode);
            const std::uint64_t key =
                (static_cast<std::uint64_t>(static_cast<std::uint32_t>(low)) << 32) |
                static_cast<std::uint32_t>(high);
            EdgeRecord& record = edges[key];
            const int direction = (firstNode < secondNode) ? 1 : -1;
            if (record.count == 0) {
                record.firstPanel = panelIndex;
                record.firstDirection = direction;
            } else if (record.count == 1) {
                record.secondPanel = panelIndex;
                record.secondDirection = direction;
            }
            record.count += 1;
        }
    }

    for (const auto& entry : edges) {
        if (entry.second.count != 2) {
            error =
                "Mesh surface is not watertight: every edge must be shared by exactly two panels";
            return false;
        }
    }

    std::vector<std::vector<std::pair<int, int>>> adjacency(
        static_cast<std::size_t>(panelCountValue));
    for (const auto& entry : edges) {
        const EdgeRecord& record = entry.second;
        const int relativeFlip = (record.firstDirection == record.secondDirection) ? 1 : 0;
        adjacency[static_cast<std::size_t>(record.firstPanel)].push_back(
            std::make_pair(record.secondPanel, relativeFlip));
        adjacency[static_cast<std::size_t>(record.secondPanel)].push_back(
            std::make_pair(record.firstPanel, relativeFlip));
    }

    std::vector<int> parity(static_cast<std::size_t>(panelCountValue), -1);
    std::vector<std::vector<int>> components;
    for (int seed = 0; seed < panelCountValue; ++seed) {
        if (parity[static_cast<std::size_t>(seed)] != -1) {
            continue;
        }
        components.emplace_back();
        std::vector<int>& component = components.back();
        std::queue<int> pending;
        parity[static_cast<std::size_t>(seed)] = 0;
        pending.push(seed);
        while (!pending.empty()) {
            const int panelIndex = pending.front();
            pending.pop();
            component.push_back(panelIndex);
            for (const auto& neighbor : adjacency[static_cast<std::size_t>(panelIndex)]) {
                const int otherPanel = neighbor.first;
                const int expectedParity =
                    parity[static_cast<std::size_t>(panelIndex)] ^ neighbor.second;
                if (parity[static_cast<std::size_t>(otherPanel)] == -1) {
                    parity[static_cast<std::size_t>(otherPanel)] = expectedParity;
                    pending.push(otherPanel);
                } else if (parity[static_cast<std::size_t>(otherPanel)] != expectedParity) {
                    error = "Mesh is not orientable: inconsistent orientation cycle around an edge";
                    return false;
                }
            }
        }
    }
    componentCountValue = static_cast<int>(components.size());
    for (int panelIndex = 0; panelIndex < panelCountValue; ++panelIndex) {
        flipFlags[static_cast<std::size_t>(panelIndex)] =
            static_cast<char>(parity[static_cast<std::size_t>(panelIndex)]);
    }

    const auto collectTriangles = [&](int panelIndex, bool flipped, Triangle out[2]) -> int {
        int nodes[4] = {};
        const int numberOfNodes = orientedNodes(panelIndex, flipped, nodes);
        Vec3 vertices[4];
        for (int index = 0; index < numberOfNodes; ++index) {
            vertices[index] = nodePositions[static_cast<std::size_t>(nodes[index] - 1)];
        }
        if (numberOfNodes == 3) {
            out[0] = Triangle{vertices[0], vertices[1], vertices[2]};
            return 1;
        }
        out[0] = Triangle{vertices[0], vertices[1], vertices[2]};
        out[1] = Triangle{vertices[0], vertices[2], vertices[3]};
        return 2;
    };

    const auto windingNumber = [&](const std::vector<int>& component, const Vec3& point) -> Real {
        Real total = 0;
        for (int panelIndex : component) {
            Triangle triangles[2];
            const bool flipped = flipFlags[static_cast<std::size_t>(panelIndex)] != 0;
            const int triangleCount = collectTriangles(panelIndex, flipped, triangles);
            for (int triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex) {
                const Triangle& triangle = triangles[triangleIndex];
                total += solidAngle(triangle.a - point, triangle.b - point, triangle.c - point);
            }
        }
        return total * fourPi;
    };

    const auto componentSignedVolume = [&](const std::vector<int>& component) -> Real {
        Real volume = 0;
        for (int panelIndex : component) {
            Triangle triangles[2];
            const bool flipped = flipFlags[static_cast<std::size_t>(panelIndex)] != 0;
            const int triangleCount = collectTriangles(panelIndex, flipped, triangles);
            for (int triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex) {
                const Triangle& triangle = triangles[triangleIndex];
                volume += dot(triangle.a, cross(triangle.b, triangle.c)) / Real(6);
            }
        }
        return volume;
    };

    const auto componentTolerance = [&](const std::vector<int>& component) -> Real {
        Real minX = 0;
        Real maxX = 0;
        Real minY = 0;
        Real maxY = 0;
        Real minZ = 0;
        Real maxZ = 0;
        bool initialized = false;
        for (int panelIndex : component) {
            const SurfaceElement& element = surfaceElements[static_cast<std::size_t>(panelIndex)];
            for (int nodeId : element.nodeIds) {
                const Vec3& position = nodePositions[static_cast<std::size_t>(nodeId - 1)];
                if (!initialized) {
                    minX = maxX = position.x;
                    minY = maxY = position.y;
                    minZ = maxZ = position.z;
                    initialized = true;
                } else {
                    minX = std::min(minX, position.x);
                    maxX = std::max(maxX, position.x);
                    minY = std::min(minY, position.y);
                    maxY = std::max(maxY, position.y);
                    minZ = std::min(minZ, position.z);
                    maxZ = std::max(maxZ, position.z);
                }
            }
        }
        const Real scale = std::max({maxX - minX, maxY - minY, maxZ - minZ});
        return Real(100) * std::numeric_limits<Real>::epsilon() * (scale * scale * scale);
    };

    for (const std::vector<int>& component : components) {
        const Real windingAtExterior = windingNumber(component, exteriorPoint);
        if (std::abs(windingAtExterior) > Real(0.25)) {
            error = "The specified point is not outside the object";
            return false;
        }
    }

    for (const std::vector<int>& component : components) {
        int probePanel = -1;
        Real bestArea = 0;
        Vec3 probeCenter{};
        Vec3 probeNormal{};
        for (int panelIndex : component) {
            int nodes[4] = {};
            const bool flipped = flipFlags[static_cast<std::size_t>(panelIndex)] != 0;
            const int numberOfNodes = orientedNodes(panelIndex, flipped, nodes);
            Vec3 vertices[4];
            for (int index = 0; index < numberOfNodes; ++index) {
                vertices[index] = nodePositions[static_cast<std::size_t>(nodes[index] - 1)];
            }
            Vec3 edgeA;
            Vec3 edgeB;
            if (numberOfNodes == 3) {
                edgeA = vertices[2] - vertices[0];
                edgeB = vertices[2] - vertices[1];
            } else {
                edgeA = vertices[2] - vertices[0];
                edgeB = vertices[3] - vertices[1];
            }
            const Vec3 normalVector = cross(edgeA, edgeB);
            const Real normalLength = norm(normalVector);
            if (!(normalLength > Real(0))) {
                continue;
            }
            const Real area = normalLength / Real(2);
            if (area > bestArea) {
                bestArea = area;
                probePanel = panelIndex;
                probeNormal = normalVector / normalLength;
                Vec3 sum{};
                for (int index = 0; index < numberOfNodes; ++index) {
                    sum = sum + vertices[index];
                }
                probeCenter = sum / Real(numberOfNodes);
            }
        }
        if (probePanel < 0) {
            error = "Cannot find a non-degenerate panel for the orientation test";
            return false;
        }

        const Real offset = Real(1.0e-4) * std::sqrt(bestArea);
        const Vec3 probePoint = probeCenter + offset * probeNormal;
        bool ambiguous = false;
        int crossings = 0;
        for (int panelIndex : component) {
            Triangle triangles[2];
            const bool flipped = flipFlags[static_cast<std::size_t>(panelIndex)] != 0;
            const int triangleCount = collectTriangles(panelIndex, flipped, triangles);
            for (int triangleIndex = 0; triangleIndex < triangleCount; ++triangleIndex) {
                if (segmentIntersectsTriangle(exteriorPoint, probePoint, triangles[triangleIndex],
                                              ambiguous)) {
                    crossings += 1;
                }
            }
        }
        bool probeInside = false;
        if (!ambiguous) {
            probeInside = (crossings % 2) != 0;
        } else {
            probeInside = std::abs(windingNumber(component, probePoint)) > Real(0.5);
        }

        if (probeInside) {
            for (int panelIndex : component) {
                flipFlags[static_cast<std::size_t>(panelIndex)] =
                    static_cast<char>(flipFlags[static_cast<std::size_t>(panelIndex)] ^ 1);
            }
        }

        const Real volume = componentSignedVolume(component);
        const Real tolerance = componentTolerance(component);
        if (volume < -tolerance) {
            error = "Failed to determine the outward orientation of a connected component";
            return false;
        }
    }

    flippedPanelCountValue = 0;
    for (char flag : flipFlags) {
        if (flag != 0) {
            flippedPanelCountValue += 1;
        }
    }
    return true;
}

} // namespace panel
