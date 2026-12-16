#include "types.hpp"
#include "geometry.hpp"
#include "edge.hpp"
#include "surface.hpp"
#include "linalg.hpp"

class Triangle3D
{
  public:

    int element_id;
    int edge_tag;
    int face_tag;
    int poly_intersect_mark;
    int periodic_tag;

    double area;
    double peri_meter;
    double edg_ang_norm;
    double pcat_edge_weight;

    Eigen::Vector3d mid_point;
    Eigen::Vector3d given_normal;

    std::vector<Edge> side;
    std::vector<int> vertex_ids;
    std::vector<int> intersect_edg;
    std::vector<Eigen::Vector3d> vertex;

    std::map<int, int> side_map;
    std::map<int, int> side_rev_map;
    std::map<int, int> vertex_ids_map;
    std::map<int, int> side_to_edge;

    Triangle3D()
    {
        element_id = 0;
        edge_tag = 0;
        face_tag = 1;
        poly_intersect_mark = 0;
        periodic_tag = 0;

        area = 0.000001;
        peri_meter = 0.000001;
        edg_ang_norm = 0.000001;
        pcat_edge_weight = 0.000001;
        mid_point << 0.0, 0.0, 0.0;
        given_normal << 0.0, 0.0, 0.0;

        for (int i = 0; i < 3; i++)
        {
            side.push_back(Edge());
            vertex_ids.push_back(0);
            vertex.push_back(Eigen::Vector3d(0, 0, 0));
        }
    }
};

struct EdgeRecord
{
    std::vector<int> key;
    int cell_id;
    int edge_index;
    EdgeRecord* next;
};

class EdgeOfficer
{
  public:

    int cur;
    double mean_edg_angle;
    std::vector<int> elements;
    std::vector<int> edge_sp_store;
    std::vector<std::vector<int>> edgeface_store;

    EdgeOfficer(int c)
    {
        cur = c;
        mean_edg_angle = 0.0;
        for (int i = 0; i < 2; i++)
        {
            edgeface_store.push_back(std::vector<int>());
        }
    }
};

std::vector<std::string> split(std::string, char);

double find_norm(Eigen::VectorXd&);

bool check_eular(int, int, int);

void pickup_shape(Geometry*);

bool check_surface_orientation(std::vector<Triangle3D*>&);

void image_3d_to_2d(std::vector<Region*>&, std::vector<Triangle3D*>&, const std::vector<double>& p_cat_curv_list);

void orient_surface(std::vector<Vertices*>&, std::vector<Triangle3D*>&, std::vector<Triangle3D*>&);

void connect_with_globe(std::vector<Vertices*>&, std::vector<Triangle3D*>&);

void make_graph(int, std::vector<ElementList*>&, std::vector<Triangle3D*>&);

void edge_descriptors(std::vector<Vertices*>&, std::vector<ElementList*>&, std::vector<Triangle3D*>&);

void establish_pbc(
std::vector<Vertices*>&, std::vector<Triangle3D*>&, std::vector<Triangle3D*>&, std::vector<ElementList*>&, double);

void rigid_body_properties(std::vector<Vertices*>&,
                           std::vector<Triangle3D*>&,
                           Eigen::Vector3d&,
                           Eigen::Vector3d&,
                           Eigen::Vector3d&,
                           Eigen::Vector3d&);

void view_graph(std::vector<Vertices*>&,
                std::vector<Triangle3D*>&,
                Eigen::Vector3d&,
                const std::filesystem::path& output_dir);

bool line_plane_intersect(Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d, Eigen::Vector3d&);

double area_polygon_3d(std::vector<Vertices>&, Eigen::Vector3d);

double intersecting_polygon(std::vector<Vertices>&,
                            std::vector<Vertices>&,
                            std::vector<Region*>&,
                            std::vector<ElementList>&,
                            Eigen::Vector3d,
                            Eigen::Vector3d,
                            std::string);
