#ifndef DOOSABIN_H
#define DOOSABIN_H
#include <vector>
#include <map>

struct EdgeKey {
    int v1, v2;
    
    EdgeKey(int a, int b) : v1(std::min(a, b)), v2(std::max(a, b)) {}
    
    bool operator<(const EdgeKey& other) const {
        if (v1 != other.v1) return v1 < other.v1;
        return v2 < other.v2;
    }
};

struct DooSabinResult {
    std::vector<Point3D> vertices;
    std::vector<std::vector<int>> faces;
};

struct FaceVertexPoint {
    int faceIdx;    
    int vertexIdx;  
    int pointIdx;   
    
    FaceVertexPoint(int f, int v, int p) : faceIdx(f), vertexIdx(v), pointIdx(p) {}
};

DooSabinResult dooSabinSubdivision(
    const std::vector<Point3D>& originalVertices,
    const std::vector<std::pair<int, int>>& originalEdges,
    const std::vector<std::vector<int>>& originalFaces) {
    
    DooSabinResult result;
    std::vector<Point3D>& newVertices = result.vertices;
    std::vector<std::vector<int>>& newFaces = result.faces;

    std::vector<Point3D> faceCentroids(originalFaces.size());
    for (size_t faceIdx = 0; faceIdx < originalFaces.size(); ++faceIdx) {
        const auto& face = originalFaces[faceIdx];
        Point3D centroid(0, 0, 0);
        for (int vertexIdx : face) {
            centroid = centroid + originalVertices[vertexIdx];
        }
        faceCentroids[faceIdx] = centroid / static_cast<double>(face.size());
    }
    
    std::map<EdgeKey, Point3D> edgeMidpoints;
    for (const auto& edge : originalEdges) {
        int v1 = edge.first;
        int v2 = edge.second;
        EdgeKey key(v1, v2);
        Point3D midpoint = (originalVertices[v1] + originalVertices[v2]) / 2.0;
        edgeMidpoints[key] = midpoint;
    }
    
    std::vector<std::map<int, int>> faceVertexToPointIdx(originalFaces.size());
    
    for (size_t faceIdx = 0; faceIdx < originalFaces.size(); ++faceIdx) {
        const auto& face = originalFaces[faceIdx];
        int n = face.size();
        
        for (int i = 0; i < n; ++i) {
            int vertexIdx = face[i];
            int prevVertexIdx = face[(i + n - 1) % n];
            int nextVertexIdx = face[(i + 1) % n];
            
            EdgeKey edge1(std::min(vertexIdx, prevVertexIdx), 
                         std::max(vertexIdx, prevVertexIdx));
            EdgeKey edge2(std::min(vertexIdx, nextVertexIdx), 
                         std::max(vertexIdx, nextVertexIdx));
            
            Point3D M1 = edgeMidpoints[edge1];
            Point3D M2 = edgeMidpoints[edge2];
            
            Point3D Q = (originalVertices[vertexIdx] + M1 + M2 + faceCentroids[faceIdx]) / 4.0;
            
            int pointIdx = newVertices.size();
            newVertices.push_back(Q);
            faceVertexToPointIdx[faceIdx][vertexIdx] = pointIdx;
        }
    }

    for (size_t faceIdx = 0; faceIdx < originalFaces.size(); ++faceIdx) {
        const auto& face = originalFaces[faceIdx];
        std::vector<int> fFaceVertices;
        
        for (int vertexIdx : face) {
            fFaceVertices.push_back(faceVertexToPointIdx[faceIdx][vertexIdx]);
        }
        
        newFaces.push_back(fFaceVertices);
    }
    
    std::map<EdgeKey, std::pair<int, int>> edgeAdjacentFaces;
    
    for (size_t faceIdx = 0; faceIdx < originalFaces.size(); ++faceIdx) {
        const auto& face = originalFaces[faceIdx];
        int n = face.size();
        
        for (int i = 0; i < n; ++i) {
            int v1 = face[i];
            int v2 = face[(i + 1) % n];
            EdgeKey edgeKey(std::min(v1, v2), std::max(v1, v2));
            
            if (edgeAdjacentFaces.find(edgeKey) == edgeAdjacentFaces.end()) {
                edgeAdjacentFaces[edgeKey] = std::make_pair(faceIdx, -1);
            } else {
                edgeAdjacentFaces[edgeKey].second = faceIdx;
            }
        }
    }
    
    for (const auto& edgeInfo : edgeAdjacentFaces) {
        const EdgeKey& edgeKey = edgeInfo.first;
        int face1 = edgeInfo.second.first;
        int face2 = edgeInfo.second.second;
        
        if (face2 == -1) continue;
        
        int q_v1_face1 = faceVertexToPointIdx[face1][edgeKey.v1];
        int q_v2_face1 = faceVertexToPointIdx[face1][edgeKey.v2];
        int q_v1_face2 = faceVertexToPointIdx[face2][edgeKey.v1];
        int q_v2_face2 = faceVertexToPointIdx[face2][edgeKey.v2];
        
        std::vector<int> quad = {q_v1_face1, q_v2_face1, q_v2_face2, q_v1_face2};
        newFaces.push_back(quad);
    }
    
    std::vector<std::vector<int>> vertexAdjacentFaces(originalVertices.size());
    for (size_t faceIdx = 0; faceIdx < originalFaces.size(); ++faceIdx) {
        for (int vertexIdx : originalFaces[faceIdx]) {
            vertexAdjacentFaces[vertexIdx].push_back(faceIdx);
        }
    }
    
    for (size_t vertexIdx = 0; vertexIdx < originalVertices.size(); ++vertexIdx) {
        const auto& adjacentFaces = vertexAdjacentFaces[vertexIdx];
        if (adjacentFaces.empty()) continue;
        
        std::vector<int> vFaceVertices;
        for (int faceIdx : adjacentFaces) {
            vFaceVertices.push_back(faceVertexToPointIdx[faceIdx][vertexIdx]);
        }
        
        newFaces.push_back(vFaceVertices);
    }
    
    return result;
}

Object3D dooSabinSubdivision(Object3D& original){
    Object3D result;

    auto r = dooSabinSubdivision(original.vertices, original.get_edges(), original.faces);
    result.name = original.name + " sub";
    result.faces = r.faces;
    result.vertices = r.vertices;
    result.pos = original.pos;
    result.color[0] = original.color[0];
    result.color[1] = original.color[1];
    result.color[2] = original.color[2];
    return result;
}

#endif