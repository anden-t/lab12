#define cimg_use_jpeg
#define cimg_OS 1

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include "utils/points.h"
#include "utils/saving.h"
#include "utils/doosabin.h"
#include "cimg/CImg.h"

using namespace cimg_library;
using namespace std;

Point3D sphericalToXYZ(double rho, double phi, double theta) {
    double phi_rad = phi * M_PI / 180.0;
    double theta_rad = theta * M_PI / 180.0;
    
    double x = rho * sin(theta_rad) * cos(phi_rad);
    double y = rho * sin(theta_rad) * sin(phi_rad);
    double z = rho * cos(theta_rad);
    
    return Point3D(x, y, z);
}

void computeCameraRotation(double phi, double theta, double rotation[3][3]) {
    double phi_rad = phi * M_PI / 180.0;
    double theta_rad = theta * M_PI / 180.0;

    double forward[3];
    forward[0] = -sin(theta_rad) * cos(phi_rad);
    forward[1] = -sin(theta_rad) * sin(phi_rad);
    forward[2] = -cos(theta_rad);
    
    double temp[3] = {0, 0, 1};
    
    double right[3];
    right[0] = forward[1] * temp[2] - forward[2] * temp[1];
    right[1] = forward[2] * temp[0] - forward[0] * temp[2];
    right[2] = forward[0] * temp[1] - forward[1] * temp[0];
    
    double right_len = sqrt(right[0]*right[0] + right[1]*right[1] + right[2]*right[2]);
    right[0] /= right_len;
    right[1] /= right_len;
    right[2] /= right_len;
    
    double up[3];
    up[0] = right[1] * forward[2] - right[2] * forward[1];
    up[1] = right[2] * forward[0] - right[0] * forward[2];
    up[2] = right[0] * forward[1] - right[1] * forward[0];
    
    rotation[0][0] = right[0];
    rotation[0][1] = right[1];
    rotation[0][2] = right[2];
    
    rotation[1][0] = up[0];
    rotation[1][1] = up[1];
    rotation[1][2] = up[2];
    
    rotation[2][0] = forward[0];
    rotation[2][1] = forward[1];
    rotation[2][2] = forward[2];
}

Point3D worldToCamera(const Point3D& point, const Point3D& cameraPos, double rotation[3][3]) {
    Point3D translated;
    translated.x = point.x - cameraPos.x;
    translated.y = point.y - cameraPos.y;
    translated.z = point.z - cameraPos.z;
    
    Point3D result;
    result.x = rotation[0][0] * translated.x + rotation[0][1] * translated.y + rotation[0][2] * translated.z;
    result.y = rotation[1][0] * translated.x + rotation[1][1] * translated.y + rotation[1][2] * translated.z;
    result.z = rotation[2][0] * translated.x + rotation[2][1] * translated.y + rotation[2][2] * translated.z;

    return result;
}

Point2D perspectiveProjection(const Point3D& point, const Point2D& center, double fov = 500.0) {
    if (point.z <= 0) {
        return Point2D(0, 0);
    }
    
    double scale = fov / point.z;
    return Point2D(point.x * scale + center.x, point.y * scale + center.y);
}

vector<Edge> getEdgesForFace(vector<Point3D> face3D, vector<Point2D> face2D){
    vector<Edge> edges;

    for (size_t i = 0; i < face3D.size(); i++){
        int nexti = (i + 1) % face2D.size();
        edges.push_back(Edge(face3D[i], face3D[nexti], face2D[i], face2D[nexti]));        
    }
    
    return edges;
}

vector<Point3D> createDodecahedronVertices() {
    const double phi = (1.0 + sqrt(5.0)) / 2.0; 
    const double a = 1.0 / phi;                 
    const double b = 1.0;
    const double c = phi;
    
    vector<Point3D> vertices = {
        {-b, -b, -b}, {b, -b, -b}, {b, b, -b}, {-b, b, -b},
        {-b, -b,  b}, {b, -b,  b}, {b, b,  b}, {-b, b,  b},
        {0, -a, -c}, {0, -a, c}, {0, a, -c}, {0, a, c},
        {-a, -c, 0}, {-a, c, 0}, {a, -c, 0}, {a, c, 0},
        {-c, 0, -a}, {-c, 0, a}, {c, 0, -a}, {c, 0, a}
    };
    
    return vertices;
}

vector<Point3D> createSphereVertices() {   
    vector<Point3D> vertices = {
        { 0.000000, 0.707107, -0.707107 },
        { 0.000000, 0.258819, -0.965926 },
        { 0.000000, -0.258819, -0.965926 },
        { 0.000000, -0.500000, -0.866025 },
        { 0.129410, 0.965926, -0.224144 },
        { 0.250000, 0.866025, -0.433013 },
        { 0.353553, 0.707107, -0.612372 },
        { 0.433013, 0.500000, -0.750000 },
        { 0.482963, 0.258819, -0.836516 },
        { 0.500000, 0.000000, -0.866025 },
        { 0.482963, -0.258819, -0.836516 },
        { 0.433013, -0.500000, -0.750000 },
        { 0.353553, -0.707107, -0.612372 },
        { 0.250000, -0.866025, -0.433013 },
        { 0.129410, -0.965926, -0.224144 },
        { 0.224144, 0.965926, -0.129410 },
        { 0.433013, 0.866025, -0.250000 },
        { 0.612372, 0.707107, -0.353553 },
        { 0.750000, 0.500000, -0.433013 },
        { 0.836516, 0.258819, -0.482963 },
        { 0.866025, 0.000000, -0.500000 },
        { 0.836516, -0.258819, -0.482963 },
        { 0.750000, -0.500000, -0.433013 },
        { 0.612372, -0.707107, -0.353553 },
        { 0.433013, -0.866025, -0.250000 },
        { 0.224144, -0.965926, -0.129410 },
        { 0.258819, 0.965926, 0.000000 },
        { 0.500000, 0.866025, 0.000000 },
        { 0.707107, 0.707107, 0.000000 },
        { 0.866025, 0.500000, 0.000000 },
        { 0.965926, 0.258819, 0.000000 },
        { 1.000000, 0.000000, 0.000000 },
        { 0.965926, -0.258819, 0.000000 },
        { 0.866025, -0.500000, 0.000000 },
        { 0.707107, -0.707107, 0.000000 },
        { 0.500000, -0.866025, 0.000000 },
        { 0.258819, -0.965926, 0.000000 },
        { 0.224144, 0.965926, 0.129410 },
        { 0.433013, 0.866025, 0.250000 },
        { 0.612372, 0.707107, 0.353553 },
        { 0.750000, 0.500000, 0.433013 },
        { 0.836516, 0.258819, 0.482963 },
        { 0.866025, 0.000000, 0.500000 },
        { 0.836516, -0.258819, 0.482963 },
        { 0.750000, -0.500000, 0.433013 },
        { 0.612372, -0.707107, 0.353553 },
        { 0.433013, -0.866025, 0.250000 },
        { 0.224144, -0.965926, 0.129410 },
        { 0.129410, 0.965926, 0.224144 },
        { 0.250000, 0.866025, 0.433013 },
        { 0.353553, 0.707107, 0.612372 },
        { 0.433013, 0.500000, 0.750000 },
        { 0.482963, 0.258819, 0.836516 },
        { 0.500000, 0.000000, 0.866025 },
        { 0.482963, -0.258819, 0.836516 },
        { 0.433013, -0.500000, 0.750000 },
        { 0.353553, -0.707107, 0.612372 },
        { 0.250000, -0.866025, 0.433013 },
        { 0.129410, -0.965926, 0.224144 },
        { 0.000000, 0.965926, 0.258819 },
        { 0.000000, 0.866025, 0.500000 },
        { -0.000000, 0.707107, 0.707107 },
        { -0.000000, 0.500000, 0.866025 },
        { -0.000000, 0.258819, 0.965926 },
        { 0.000000, 0.000000, 1.000000 },
        { -0.000000, -0.258819, 0.965926 },
        { -0.000000, -0.500000, 0.866025 },
        { -0.000000, -0.707107, 0.707107 },
        { 0.000000, -0.866025, 0.500000 },
        { 0.000000, -0.965926, 0.258819 },
        { -0.129410, 0.965926, 0.224144 },
        { -0.250000, 0.866025, 0.433013 },
        { -0.353553, 0.707107, 0.612372 },
        { -0.433013, 0.500000, 0.750000 },
        { -0.482963, 0.258819, 0.836516 },
        { -0.500000, 0.000000, 0.866025 },
        { -0.482963, -0.258819, 0.836516 },
        { -0.433013, -0.500000, 0.750000 },
        { -0.353553, -0.707107, 0.612372 },
        { -0.250000, -0.866025, 0.433013 },
        { -0.129410, -0.965926, 0.224144 },
        { -0.224144, 0.965926, 0.129410 },
        { -0.433013, 0.866025, 0.250000 },
        { -0.612372, 0.707107, 0.353553 },
        { -0.750000, 0.500000, 0.433013 },
        { -0.836516, 0.258819, 0.482963 },
        { -0.866025, 0.000000, 0.500000 },
        { -0.836516, -0.258819, 0.482963 },
        { -0.750000, -0.500000, 0.433013 },
        { -0.612372, -0.707107, 0.353553 },
        { -0.433013, -0.866025, 0.250000 },
        { -0.224144, -0.965926, 0.129410 },
        { 0.000000, 1.000000, 0.000000 },
        { -0.258819, 0.965926, 0.000000 },
        { -0.500000, 0.866025, 0.000000 },
        { -0.707107, 0.707107, -0.000000 },
        { -0.866025, 0.500000, -0.000000 },
        { -0.965926, 0.258819, -0.000000 },
        { -1.000000, 0.000000, 0.000000 },
        { -0.965926, -0.258819, -0.000000 },
        { -0.866025, -0.500000, -0.000000 },
        { -0.707107, -0.707107, -0.000000 },
        { -0.500000, -0.866025, 0.000000 },
        { -0.258819, -0.965926, 0.000000 },
        { -0.224144, 0.965926, -0.129410 },
        { -0.433013, 0.866025, -0.250000 },
        { -0.612372, 0.707107, -0.353553 },
        { -0.750000, 0.500000, -0.433013 },
        { -0.836516, 0.258819, -0.482963 },
        { -0.866025, 0.000000, -0.500000 },
        { -0.836516, -0.258819, -0.482963 },
        { -0.750000, -0.500000, -0.433013 },
        { -0.612372, -0.707107, -0.353553 },
        { -0.433013, -0.866025, -0.250000 },
        { -0.224144, -0.965926, -0.129410 },
        { -0.129410, 0.965926, -0.224144 },
        { -0.250000, 0.866025, -0.433013 },
        { -0.353553, 0.707107, -0.612372 },
        { -0.433013, 0.500000, -0.750000 },
        { -0.482963, 0.258819, -0.836516 },
        { -0.500000, 0.000000, -0.866025 },
        { -0.482963, -0.258819, -0.836516 },
        { -0.433013, -0.500000, -0.750000 },
        { -0.353553, -0.707107, -0.612372 },
        { -0.250000, -0.866025, -0.433013 },
        { -0.129410, -0.965926, -0.224144 },
        { 0.000000, 0.965926, -0.258819 },
        { 0.000000, 0.866025, -0.500000 },
        { 0.000000, 0.500000, -0.866025 },
        { 0.000000, 0.000000, -1.000000 },
        { 0.000000, -0.707107, -0.707107 },
        { 0.000000, -0.866025, -0.500000 },
        { 0.000000, -0.965926, -0.258819 },
        { 0.000000, -1.000000, 0.000000 },
    };
    
    return vertices;
}

vector<vector<int>> createSphereFaces(){
    vector<vector<int>> faces = {
        { 128, 0, 6, 7 },
        { 132, 131, 13, 14 },
        { 126, 92, 4 },
        { 3, 2, 10, 11 },
        { 1, 128, 7, 8 },
        { 133, 132, 14 },
        { 127, 126, 4, 5 },
        { 130, 3, 11, 12 },
        { 129, 1, 8, 9 },
        { 0, 127, 5, 6 },
        { 131, 130, 12, 13 },
        { 2, 129, 9, 10 },
        { 5, 4, 15, 16 },
        { 12, 11, 22, 23 },
        { 9, 8, 19, 20 },
        { 6, 5, 16, 17 },
        { 13, 12, 23, 24 },
        { 10, 9, 20, 21 },
        { 7, 6, 17, 18 },
        { 14, 13, 24, 25 },
        { 4, 92, 15 },
        { 11, 10, 21, 22 },
        { 8, 7, 18, 19 },
        { 133, 14, 25 },
        { 25, 24, 35, 36 },
        { 15, 92, 26 },
        { 22, 21, 32, 33 },
        { 19, 18, 29, 30 },
        { 133, 25, 36 },
        { 16, 15, 26, 27 },
        { 23, 22, 33, 34 },
        { 20, 19, 30, 31 },
        { 17, 16, 27, 28 },
        { 24, 23, 34, 35 },
        { 21, 20, 31, 32 },
        { 18, 17, 28, 29 },
        { 28, 27, 38, 39 },
        { 35, 34, 45, 46 },
        { 32, 31, 42, 43 },
        { 29, 28, 39, 40 },
        { 36, 35, 46, 47 },
        { 26, 92, 37 },
        { 33, 32, 43, 44 },
        { 30, 29, 40, 41 },
        { 133, 36, 47 },
        { 27, 26, 37, 38 },
        { 34, 33, 44, 45 },
        { 31, 30, 41, 42 },
        { 133, 47, 58 },
        { 38, 37, 48, 49 },
        { 45, 44, 55, 56 },
        { 42, 41, 52, 53 },
        { 39, 38, 49, 50 },
        { 46, 45, 56, 57 },
        { 43, 42, 53, 54 },
        { 40, 39, 50, 51 },
        { 47, 46, 57, 58 },
        { 37, 92, 48 },
        { 44, 43, 54, 55 },
        { 41, 40, 51, 52 },
        { 51, 50, 61, 62 },
        { 58, 57, 68, 69 },
        { 48, 92, 59 },
        { 55, 54, 65, 66 },
        { 52, 51, 62, 63 },
        { 133, 58, 69 },
        { 49, 48, 59, 60 },
        { 56, 55, 66, 67 },
        { 53, 52, 63, 64 },
        { 50, 49, 60, 61 },
        { 57, 56, 67, 68 },
        { 54, 53, 64, 65 },
        { 61, 60, 71, 72 },
        { 68, 67, 78, 79 },
        { 65, 64, 75, 76 },
        { 62, 61, 72, 73 },
        { 69, 68, 79, 80 },
        { 59, 92, 70 },
        { 66, 65, 76, 77 },
        { 63, 62, 73, 74 },
        { 133, 69, 80 },
        { 60, 59, 70, 71 },
        { 67, 66, 77, 78 },
        { 64, 63, 74, 75 },
        { 74, 73, 84, 85 },
        { 133, 80, 91 },
        { 71, 70, 81, 82 },
        { 78, 77, 88, 89 },
        { 75, 74, 85, 86 },
        { 72, 71, 82, 83 },
        { 79, 78, 89, 90 },
        { 76, 75, 86, 87 },
        { 73, 72, 83, 84 },
        { 80, 79, 90, 91 },
        { 70, 92, 81 },
        { 77, 76, 87, 88 },
        { 84, 83, 95, 96 },
        { 91, 90, 102, 103 },
        { 81, 92, 93 },
        { 88, 87, 99, 100 },
        { 85, 84, 96, 97 },
        { 133, 91, 103 },
        { 82, 81, 93, 94 },
        { 89, 88, 100, 101 },
        { 86, 85, 97, 98 },
        { 83, 82, 94, 95 },
        { 90, 89, 101, 102 },
        { 87, 86, 98, 99 },
        { 98, 97, 108, 109 },
        { 95, 94, 105, 106 },
        { 102, 101, 112, 113 },
        { 99, 98, 109, 110 },
        { 96, 95, 106, 107 },
        { 103, 102, 113, 114 },
        { 93, 92, 104 },
        { 100, 99, 110, 111 },
        { 97, 96, 107, 108 },
        { 133, 103, 114 },
        { 94, 93, 104, 105 },
        { 101, 100, 111, 112 },
        { 108, 107, 118, 119 },
        { 133, 114, 125 },
        { 105, 104, 115, 116 },
        { 112, 111, 122, 123 },
        { 109, 108, 119, 120 },
        { 106, 105, 116, 117 },
        { 113, 112, 123, 124 },
        { 110, 109, 120, 121 },
        { 107, 106, 117, 118 },
        { 114, 113, 124, 125 },
        { 104, 92, 115 },
        { 111, 110, 121, 122 },
        { 121, 120, 129, 2 },
        { 118, 117, 0, 128 },
        { 125, 124, 131, 132 },
        { 115, 92, 126 },
        { 122, 121, 2, 3 },
        { 119, 118, 128, 1 },
        { 133, 125, 132 },
        { 116, 115, 126, 127 },
        { 123, 122, 3, 130 },
        { 120, 119, 1, 129 },
        { 117, 116, 127, 0 },
        { 124, 123, 130, 131 },
    };
    return faces;
}

vector<vector<int>> createDodecahedronFaces(){
    vector<vector<int>> faces = {
        {0, 8, 1, 14, 12},
        {8, 10, 2, 18, 1},
        {0, 16, 17, 4, 12},
        {18, 19, 5, 14, 1},
        {5, 9, 11, 6, 19},
        {3, 13, 7, 17, 16},
        {9, 5, 14, 12, 4},
        {18, 19, 6, 15, 2},
        {2, 15, 13, 3, 10},
        {15, 13, 7, 11, 6},
        {3, 16, 0, 8, 10},
        {9, 4, 17, 7, 11}
    };
    return faces;
}

vector<Point3D> createCubeVertices(){
    vector<Point3D> vertices ={
        Point3D(-1, -1, -1), 
        Point3D(1, -1, -1),  
        Point3D(1, 1, -1),   
        Point3D(-1, 1, -1),  
        Point3D(-1, -1, 1),  
        Point3D(1, -1, 1),   
        Point3D(1, 1, 1),    
        Point3D(-1, 1, 1)    
    };
    return vertices;
}

vector<vector<int>> createCubeFaces(){
    vector<vector<int>> faces = {
        {0, 1, 2, 3},
        {4, 5, 6, 7},
        {0, 1, 5, 4},
        {1, 2, 6, 5},
        {2, 3, 7, 6},
        {3, 0, 4, 7}
    };
    return faces;
}

void rasterizeFace(vector<Edge> edges, CImg<unsigned char>& img, double* zbuff, const unsigned char color[3]) {
    int miny = 0;
    int maxy = img.height();

    vector<Edge> active_edges;
    for (int y = miny; y < maxy; y++)
    {
        for (const auto& edge : edges)
            if (ceil(edge.y_min) == y)
                active_edges.push_back(edge);
        
        if(!active_edges.empty()){
            std::sort(active_edges.begin(), active_edges.end(),
                [](Edge a, Edge b) {
                    return a.x_min < b.x_min;
                });

            for (size_t i = 0; i + 1 < active_edges.size(); i += 2) {
                int x_start = active_edges[i].m < 0 ? ceil(active_edges[i].x_max) :  ceil(active_edges[i].x_min);
                x_start = max(x_start, static_cast<int>(ceil(min(active_edges[i].first_screen.x, active_edges[i].second_screen.x))));
                int x_end = active_edges[i + 1].m  > 0 ? ceil(active_edges[i + 1].x_min) : ceil(active_edges[i + 1].x_max);
                x_end = min(x_end, static_cast<int>(ceil(max(active_edges[i + 1].first_screen.x, active_edges[i + 1].second_screen.x))));
                double z_start = active_edges[i].dz * (y - active_edges[i].y_min) + active_edges[i].z;
                double z_end = active_edges[i + 1].dz * (y - active_edges[i + 1].y_min) + active_edges[i + 1].z;
                double dz = (z_end - z_start) / (x_end - x_start);
                for (int x = x_start; x < x_end; x++){
                    if(x > 0 && x < img.width() && y > 0 && y < img.height()){
                        double z = (x - x_start) * dz + z_start;
                        int index = (y * img.width() + x);
                        if(z < zbuff[index]) {
                            img.draw_point(x, y, color);
                            zbuff[index] = z;
                        }
                    }
                }
            }

            active_edges.erase(
                std::remove_if(active_edges.begin(), active_edges.end(),
                    [y](Edge edge) {
                        return ceil(edge.y_max) <= y;
                    }),
                active_edges.end());
            
            for (auto& e : active_edges) {
                if(e.slope != INFINITY && e.slope != NAN) {
                    e.x_min += e.slope;
                    e.x_max -= e.slope;
                }
            }
        }
    }
}

void draw3DObject(Object3D obj, CImg<unsigned char>& img, double* zbuff, Point3D cameraPos, double rotation[3][3]){
    
    Point2D imgCenter =  { static_cast<double>(img.width() / 2), static_cast<double>(img.height() / 2) };

    vector<Point3D> cameraVertices;
    vector<Point3D> objectVertices = obj.get_vertices();
    for (const auto& vertex : objectVertices) {
        cameraVertices.push_back(worldToCamera(vertex, cameraPos, rotation));
    }

    vector<Point2D> projectedVertices;
    for (const auto& vertex : cameraVertices) {
        projectedVertices.push_back(perspectiveProjection(vertex, imgCenter));
    }
    
    for (const auto& f : obj.faces) {
        vector<Point3D> face3D;
        for (const auto& v : f)
            face3D.push_back(cameraVertices[v]);

        vector<Point2D> face2D;
        for (const auto& v : f)
            face2D.push_back(projectedVertices[v]);

        //rasterizeFace(getEdgesForFace(face3D, face2D), img, zbuff, obj.color);
    }

     for (const auto& edge : obj.get_edges()){
        if (cameraVertices[edge.first].z > 0 && cameraVertices[edge.second].z > 0)
        {
            auto p1 = projectedVertices[edge.first];
            auto p2 = projectedVertices[edge.second];
            int x1 = static_cast<int>(p1.x);
            int y1 = static_cast<int>(p1.y);
            int x2 = static_cast<int>(p2.x);
            int y2 = static_cast<int>(p2.y);
            
            img.draw_line(x1, y1, x2, y2, obj.color);
        }
    } 
}


int main() {
    
    double rho = 10.0;     
    double phi = 10.0;     
    double theta = 15.0;

    CImg<unsigned char> img(1000, 1000, 1, 3, 0);
    double* zbuff = new double[img.width() * img.height()];
    
    unsigned char white[3] = {255, 255, 255};
    img.fill(0);
    
    vector<Object3D> objects;
    Object3D cube = { {0, 0, 0}, "Cube", createCubeVertices(), createCubeFaces(), { 255, 0, 0} };
    Object3D dodecahedron = { {0, 0, 0}, "Dodecahedron", createDodecahedronVertices(), createDodecahedronFaces(), {0, 255, 0} };
    Object3D sphere = { {0, 0, 0}, "Sphere", createSphereVertices(), createSphereFaces(), {0, 0, 255} };
    
    Object3D original = cube;

    int subCount = 0;
    objects.push_back(original);

    CImgDisplay display(img, "lab12");

    for (size_t i = 0; i < img.width() * img.height(); i++) zbuff[i] = numeric_limits<double>::max();
    img.fill(0);

    Point3D cameraPos = sphericalToXYZ(rho, phi, theta);
    double rotation[3][3];
    computeCameraRotation(phi, theta, rotation);
    
    for(const auto& obj : objects)
        draw3DObject(obj, img, zbuff, cameraPos, rotation); 

    display.display(img);
    
    bool updated = true;
    while (!display.is_closed()) {
        
        display.wait();
        
        if (display.key()) {
            
            switch (display.key()) {
                case cimg::keyARROWUP:
                    if (theta < 179) {
                        theta += 5;
                        updated = true;
                    }
                    break;
                case cimg::keyARROWDOWN:
                    if (theta > 1) {
                        theta -= 5;
                        updated = true;
                    }
                    break;
                case cimg::keyARROWLEFT:
                    phi -= 5;
                    if (phi < 0) phi += 360;
                    updated = true;
                    break;
                case cimg::keyARROWRIGHT:
                    phi += 5;
                    if (phi >= 360) phi -= 360;
                    updated = true;
                    break;
                case cimg::keyPAGEUP:
                    rho += 1;
                    if (rho > 20) rho = 20;
                    updated = true;
                    break;
                case cimg::keyPAGEDOWN:
                    rho -= 1;
                    if (rho < 2) rho = 2;
                    updated = true;
                    break;
                case cimg::keyQ:
                    subCount++;
                    updated = true;
                    break;
                case cimg::keyE:
                    if(subCount > 0) subCount--;
                    updated = true;
                    break;
                case cimg::key1:
                    original = cube;
                    updated = true;
                    break;
                case cimg::key2:
                    original = dodecahedron;
                    updated = true;
                    break;
                case cimg::key3:
                    original = sphere;
                    updated = true;
                    break;
            }
        }

        if(updated) {
            updated = false;
            objects.clear();
            Object3D sub = original;
            for (size_t i = 0; i < subCount; i++)
            {
                sub = dooSabinSubdivision(sub);
            }
            
            objects.push_back(sub);
            for (size_t i = 0; i < img.width() * img.height(); i++) zbuff[i] = numeric_limits<double>::max();
            img.fill(0);

            Point3D cameraPos = sphericalToXYZ(rho, phi, theta);
            double rotation[3][3];
            computeCameraRotation(phi, theta, rotation);
            
            for(const auto& obj : objects)
                draw3DObject(obj, img, zbuff, cameraPos, rotation); 

            display.display(img);
        }
    }

    FileObj fileObj;
    fileObj.create("file.obj");
    for (const auto& obj : objects)
        fileObj.add(obj);
    fileObj.end();
    return 0;
}