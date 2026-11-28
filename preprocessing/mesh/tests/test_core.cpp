#include "CrossSectionTemplate.hpp"
#include "BSpline.hpp"
#include "GeometryDiagnostics.hpp"
#include "HexMesh.hpp"
#include "MeshGenerator.hpp"
#include "CrossSectionTemplate.hpp"
#include "SwcGraph.hpp"
#include "MeshConfig.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace {

void Require(bool condition, const char* message)
{
	if (!condition) throw std::runtime_error(message);
}

template<class Function>
void RequireFailure(Function function, const std::string& expected)
{
	try { function(); }
	catch (const std::exception& error) {
		Require(std::string(error.what()).find(expected) != std::string::npos,
			"failure message did not contain expected text");
		return;
	}
	throw std::runtime_error("expected operation to fail");
}

}

int main(int argc, char** argv)
{
	using namespace tubular;
	if (argc != 2) throw std::runtime_error("usage: mesh_core_test TEMPLATE_DIR");
	Require(Norm(RotateSurface({1,0,0}, {0,0,1}, {0,1,0})-Vec3{1,0,0}) < 1.0e-12,
		"shortest rotation changed an orthogonal vector");

	const auto samples = SampleBranch({{0,0,0},{5,0,0},{10,0,0}}, {1,1,1}, 0.5, 4);
	Require(samples.size() >= 4, "B-spline produced too few samples");
	Require(Norm(samples.front().point-Vec3{0,0,0}) < 1.0e-12, "B-spline start mismatch");
	Require(Norm(samples.back().point-Vec3{10,0,0}) < 1.0e-12, "B-spline end mismatch");
	for (const auto& sample : samples)
		Require(sample.tangent.x > 0.0 && std::abs(sample.tangent.y) < 1.0e-12, "B-spline tangent mismatch");
	BranchSamplingOptions short_options;
	short_options.target_spacing=0.25;
	RequireFailure([&] { SampleBranch({{0,0,0},{1,0,0}}, {1,1}, short_options, 2, "short arm"); },
		"insufficient bifurcation clearance");
	Require(std::abs(TemplateRadiusCompensation(8)-6.0/(4.0+std::sqrt(2.0)))<1.0e-14,
		"radius compensation for an eight-point boundary");
	auto compensated=GenerateCircularTemplates(1.0);
	const auto uncompensated=compensated;
	CompensateTemplateRadius(compensated);
	for(std::size_t i=0;i<compensated.circle.size();++i)
		Require(Norm(compensated.circle[i]-uncompensated.circle[i]*TemplateRadiusCompensation(8))<1.0e-14,
			"template compensation must scale every circle point uniformly");
	Require(std::abs(Norm(compensated.circle[compensated.boundary_circle.front()])
		-TemplateRadiusCompensation(8))<1.0e-12,"compensated boundary radius");
	BranchSamplingOptions explicit_options;
	explicit_options.target_spacing=0.5;
	const auto explicit_clearance_samples=SampleBranch(
		{{0,0,0},{0.1,0,0},{5,0,0}}, {1,1,1}, explicit_options,
		BranchClearance{2.0,0.0},2,"explicit clearance");
	Require(std::abs(explicit_clearance_samples[1].point.x-2.0)<1.0e-10,
		"explicit clearance was not inserted at its arc-length position");
	BranchSamplingOptions tiny_tail_options;
	tiny_tail_options.target_spacing=0.1;
	const auto tiny_tail=SampleBranch({{0,0,0},{1.59,0,0}}, {1,1}, tiny_tail_options,2,"short ordinary tail");
	Require(tiny_tail.size()==3,"terminal arm unnecessarily subdivided its ordinary margin");
	Require(std::abs(tiny_tail.back().point.x-1.59)<1.e-10,"terminal moved during tail sampling");
	Require(tiny_tail[2].point.x-tiny_tail[1].point.x>0.089,"ordinary tail was halved");
	SwcGraph tangent_graph;
	tangent_graph.nodes.resize(3);
	tangent_graph.nodes[0].parent=-1;tangent_graph.nodes[0].position={0,0,0};
	tangent_graph.nodes[1].parent=0;tangent_graph.nodes[1].position={1.8,0,0};
	tangent_graph.nodes[2].parent=1;tangent_graph.nodes[2].position={1.85,0.01,0};
	for(auto& node:tangent_graph.nodes) node.diameter=1;
	tangent_graph.RebuildChildren();tangent_graph.Validate();
	const auto tangents=SectionLayerTangents(tangent_graph);
	Require(Dot(tangents[1],tangents[2])>0.9999,"nonuniform tangent retained a long-span direction jump");
	SwcGraph spline_input=tangent_graph;
	spline_input.nodes[1].position={3,1,0};spline_input.nodes[2].position={6,0,0};
	MeshParameters spline_parameters;spline_parameters.segment_length=0.5;
	const auto spline_graph=SmoothSkeleton(spline_input,spline_parameters);
	BranchSamplingOptions spline_options;spline_options.target_spacing=0.5;
	const auto expected_samples=SampleBranch({{0,0,0},{3,1,0},{6,0,0}},
		{1,1,1},spline_options,4,"persisted tangent fixture");
	const auto spline_section=spline_graph.Sections().front();
	Require(spline_section.size()==expected_samples.size(),"spline tangent sample count mismatch");
	const auto spline_path=std::filesystem::temp_directory_path()/"tubular-spline-tangents-test.swc";
	spline_graph.Write(spline_path);
	const auto restored_spline=SwcGraph::Read(spline_path);
	const auto restored_tangents=SectionLayerTangents(restored_spline);
	for(std::size_t i=0;i<spline_section.size();++i) {
		const int node=spline_section[i];
		Require(Norm(restored_tangents[node]-Normalized(expected_samples[i].tangent,"expected tangent"))<1.e-12,
			"B-spline tangent lost or replaced during SWC round trip");
	}
	auto incomplete_spline=restored_spline;
	incomplete_spline.nodes[0].spline_tangent={};
	RequireFailure([&] { SectionLayerTangents(incomplete_spline); },"incomplete or invalid");
	incomplete_spline.Write(spline_path);
	RequireFailure([&] { SwcGraph::Read(spline_path); },"incomplete B-spline tangent");
	{
		std::ofstream malformed(spline_path);
		malformed<<"# tubular_tangent_v1 1 0 0 0\n1 2 0 0 0 1 -1\n2 2 1 0 0 1 1\n";
	}
	RequireFailure([&] { SwcGraph::Read(spline_path); },"invalid or duplicate");
	std::filesystem::remove(spline_path);
	BranchSamplingOptions synthetic_options;
	synthetic_options.target_spacing=0.1;
	synthetic_options.synthetic_port_extensions=true;
	const auto synthetic_child=SampleBranch({{0,0,0},{0.5,0,0}},{1,1},synthetic_options,2,"synthetic child");
	Require(Norm(synthetic_child.front().point)<1.e-12,"synthetic extension moved junction");
	Require(std::abs(synthetic_child.back().point.x-3.5)<1.e-10,"synthetic downstream length wrong");
	const auto synthetic_parent=SampleBranch({{0,0,0},{0.5,0,0}},{1,1},synthetic_options,3,"synthetic parent");
	Require(std::abs(synthetic_parent.front().point.x+3)<1.e-10,"synthetic upstream direction wrong");
	Require(std::abs(synthetic_parent.back().point.x-0.5)<1.e-10,"synthetic extension moved parent junction");
	for(const auto& sample:synthetic_child) Require(std::abs(sample.diameter-1)<1.e-12,"extension changed radius");
	RequireFailure([&] { SampleBranch({{0,0,0},{0.5,0,0}},{1,1},synthetic_options,1,"close junctions"); },
		"insufficient bifurcation clearance");
	BranchSamplingOptions adaptive_options;
	BranchSamplingOptions clearance_options;
	clearance_options.target_spacing=0.1;
	const auto tapered_up=SampleBranch({{0,0,0},{3,0,0},{6,0,0}},
		{3,2,1},clearance_options,3,"tapered upstream regression");
	const auto& up_layer=tapered_up[tapered_up.size()-2];
	Require(Norm(up_layer.point-tapered_up.back().point)+1.0e-10>=
		std::max(up_layer.diameter,tapered_up.back().diameter),
		"upstream layer ignores local diameter");
	const auto tapered_down=SampleBranch({{0,0,0},{3,0,0},{6,0,0}},
		{1,2,3},clearance_options,2,"tapered downstream regression");
	Require(Norm(tapered_down[1].point-tapered_down[0].point)+1.0e-10>=
		1.5*std::max(tapered_down[1].diameter,tapered_down[0].diameter),
		"downstream layer ignores local diameter");
	const auto curved_clearance=SampleBranch({{0,0,0},{2,2,0},{5,0,0}},
		{1,1,1},clearance_options,2,"curved chord clearance regression");
	Require(Norm(curved_clearance[1].point-curved_clearance[0].point)+1.0e-10>=1.5,
		"reserved arc does not satisfy physical chord clearance");
	RequireFailure([&] { SampleBranch({{0,0,0},{1,0,0},{2,0,0}},
		{1,1,1},clearance_options,1,"short internal edge regression"); },
		"insufficient bifurcation clearance");
	adaptive_options.target_spacing=10.0;
	adaptive_options.max_spacing_over_diameter=10.0;
	adaptive_options.max_turn_degrees=5.0;
	adaptive_options.max_diameter_change_fraction=0.05;
	const auto adaptive_samples=SampleBranch(
		{{0,0,0},{1,0,0},{1,1,0}}, {1,3,1}, adaptive_options, 4, "adaptive bend");
	Require(adaptive_samples.size()>10,"adaptive bend was not refined");
	for(std::size_t i=1;i<adaptive_samples.size();++i) {
		const auto& first=adaptive_samples[i-1];
		const auto& second=adaptive_samples[i];
		const double angle=std::acos(ClampUnit(Dot(
			Normalized(first.tangent,"test tangent"),Normalized(second.tangent,"test tangent"))))
			*180.0/std::acos(-1.0);
		Require(angle<=5.000001,"adaptive sampling exceeded the tangent-turn limit");
		Require(std::abs(second.diameter-first.diameter)
			/std::min(first.diameter,second.diameter)<=0.050001,
			"adaptive sampling exceeded the diameter-change limit");
	}
	const auto legacy_parameters_path=std::filesystem::temp_directory_path()
		/"tubularflowiga-mesh-parameters.txt";
	{
		std::ofstream output(legacy_parameters_path);
		output<<"n_noisesmooth 0\nratio_bifur_node 0.2\nratio_noisesmooth 0\n"
			<<"seg_length 0.5\nratio_refine 0.25\n";
	}
	Require(std::abs(MeshParameters::Read(legacy_parameters_path).segment_length-0.5)<1.0e-12,
		"valid legacy mesh parameters were rejected");
	{
		std::ofstream output(legacy_parameters_path);
		output<<"misspelled_name 0\nratio_bifur_node 0.2\nratio_noisesmooth 0\n"
			<<"seg_length 0.5\nratio_refine 0.25\n";
	}
	RequireFailure([&] { MeshParameters::Read(legacy_parameters_path); },
		"legacy mesh parameter names or order are invalid");
	std::filesystem::remove(legacy_parameters_path);

	const auto mesh_configuration=iga::ParseThreeDMeshCaseConfiguration(R"json({
		"schema_version":4,"dimension":"3d",
		"geometry":{"kind":"swc_network","file":"skeleton_initial.swc","length_scale_to_m":0.001},
		"mesh":{
			"smoothing":{"iterations":2,"bifurcation_ratio":0.1,"noise_ratio":0.05},
			"centerline":{"target_spacing":0.5,"max_spacing_over_diameter":1.0,
				"max_turn_degrees":12,"max_diameter_change_fraction":0.15,
				"maximum_curvature_radius_product":0.8},
			"junction":{"max_spacing_over_diameter":0.25,
				"upstream_clearance_over_diameter":1.0,"downstream_clearance_over_diameter":1.5,
				"minimum_angle_degrees":10,"maximum_radius_ratio":8,"optimization_iterations":4},
			"quality":{"minimum_scaled_jacobian":0.1,"check_self_intersection":true,
				"collision_safety_factor":1.0}
		}
	})json");
	Require(mesh_configuration.mesh.smoothing.iterations==2,"schema-v4 smoothing parse mismatch");
	Require(mesh_configuration.geometry.file=="skeleton_initial.swc","schema-v4 geometry parse mismatch");

	std::vector<Vec3> cube{{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},
		{-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1}};
	std::vector<Hex> elements{{0,1,2,3,4,5,6,7}};
	const auto quality = EvaluateHexQuality(cube, elements);
	Require(quality.bad_elements == 0, "unit cube reported invalid");
	Require(std::abs(quality.minimum_determinant-1.0) < 1.0e-12, "unit cube determinant mismatch");
	Require(std::abs(quality.minimum_scaled_jacobian-1.0) < 1.0e-12, "unit cube scaled Jacobian mismatch");
	ControlMesh diagnostic_cube;
	diagnostic_cube.points=cube;diagnostic_cube.elements=elements;
	diagnostic_cube.labels.assign(8,0);
	const auto diagnostic_path=std::filesystem::temp_directory_path()/"tubular-diagnostic-test.vtk";
	WriteDiagnosticMeshVtk(diagnostic_cube,0.1,diagnostic_path);
	{
		std::ifstream input(diagnostic_path);
		const std::string text((std::istreambuf_iterator<char>(input)),{});
		Require(text.find("CELL_DATA 1")!=std::string::npos,"diagnostic cell count missing");
		Require(text.find("SCALARS quality_failed int 1\nLOOKUP_TABLE default\n0")!=std::string::npos,
			"valid cube diagnostic flag wrong");
		Require(text.find("diagnostic_only_DO_NOT_SIMULATE")!=std::string::npos,
			"diagnostic-only marker missing");
	}
	for(auto& point:diagnostic_cube.points) point.x=-point.x;
	WriteDiagnosticMeshVtk(diagnostic_cube,0.1,diagnostic_path);
	{
		std::ifstream input(diagnostic_path);
		const std::string text((std::istreambuf_iterator<char>(input)),{});
		Require(text.find("SCALARS quality_failed int 1\nLOOKUP_TABLE default\n1")!=std::string::npos,
			"inverted cube diagnostic flag missing");
	}
	std::filesystem::remove(diagnostic_path);
	std::vector<Vec3> small_cube=cube;
	for(auto& point:small_cube) point*=1.0e-6;
	const auto small_quality=EvaluateHexQuality(small_cube,elements);
	Require(small_quality.bad_elements==0
		&&std::abs(small_quality.minimum_scaled_jacobian-1.0)<1.0e-12,
		"scaled Jacobian changed with coordinate units");
	std::vector<Vec3> overlapping=cube;
	auto shifted_cube=cube;
	for(auto& point:shifted_cube) point+=Vec3{1.0,0.25,0.5};
	overlapping.insert(overlapping.end(),shifted_cube.begin(),shifted_cube.end());
	std::vector<Hex> overlapping_elements{{0,1,2,3,4,5,6,7},{8,9,10,11,12,13,14,15}};
	Require(EvaluateBoundarySelfIntersections(overlapping,overlapping_elements).intersections==1,
		"overlapping disconnected cubes were not detected");
	for(auto& point:overlapping) point*=1.0e-12;
	Require(EvaluateBoundarySelfIntersections(overlapping,overlapping_elements).intersections==1,
		"scale-independent surface intersection check failed");

	const auto obj_path = std::filesystem::temp_directory_path()/"tubularflowiga-radius-skeleton.obj";
	{
		std::ofstream output(obj_path);
		output << "v 0 0 0 2 0 0\n"
			<< "v 1 0 0 1 0 0\n"
			<< "v 2 1 0 0.5 0 0\n"
			<< "v 2 -1 0 0.5 0 0\n"
			<< "l 1 2\n"
			<< "l 2 3\n"
			<< "l 2 4\n";
	}
	const auto obj_graph = SwcGraph::Read(obj_path);
	Require(obj_graph.nodes.size() == 4, "OBJ skeleton vertex count mismatch");
	Require(obj_graph.root() == 0, "OBJ skeleton inferred root mismatch");
	Require(obj_graph.nodes[0].diameter == 4.0, "OBJ skeleton radius conversion mismatch");
	Require(obj_graph.nodes[1].children.size() == 2, "OBJ skeleton orientation mismatch");
	const auto normalized_path = std::filesystem::temp_directory_path()/"tubularflowiga-normalized.swc";
	const auto vtp_path = std::filesystem::temp_directory_path()/"tubularflowiga-skeleton.vtp";
	obj_graph.WriteNormalized(normalized_path);
	obj_graph.WriteVisualizationVtp(vtp_path);
	Require(SwcGraph::Read(normalized_path).nodes.size() == 4,
		"normalized OBJ-to-SWC output is invalid");
	{
		std::ifstream input(vtp_path);
		const std::string contents((std::istreambuf_iterator<char>(input)),
			std::istreambuf_iterator<char>());
		Require(contents.find("Name=\"radius\"") != std::string::npos,
			"skeleton VTP is missing radius");
		Require(contents.find("Name=\"branch_id\"") != std::string::npos,
			"skeleton VTP is missing branch_id");
	}
	std::filesystem::remove(obj_path);
	std::filesystem::remove(normalized_path);
	std::filesystem::remove(vtp_path);

	const auto invalid_obj_path = std::filesystem::temp_directory_path()/"tubularflowiga-surface.obj";
	{
		std::ofstream output(invalid_obj_path);
		output << "v 0 0 0 1 0 0\n"
			<< "v 1 0 0 1 0 0\n"
			<< "f 1 2 1\n";
	}
	RequireFailure([&] { SwcGraph::Read(invalid_obj_path); }, "supports only v and l");
	std::filesystem::remove(invalid_obj_path);

	SwcGraph graph;
	graph.nodes.resize(4);
	graph.nodes[0].parent=-1;
	graph.nodes[1].parent=0;
	graph.nodes[2].parent=1;
	graph.nodes[3].parent=1;
	for (int i=0; i<4; ++i) { graph.nodes[i].position={double(i),0,0}; graph.nodes[i].diameter=1.0; }
	graph.nodes[2].position={2,1,0};
	graph.nodes[3].position={2,-1,0};
	graph.RebuildChildren();
	graph.Validate();
	Require(graph.Sections().size() == 3, "branch section extraction mismatch");
	SwcGraph multiway = graph;
	multiway.nodes.push_back({});
	multiway.nodes.back().parent = 1;
	multiway.nodes.back().position = {2,0,1};
	multiway.nodes.back().diameter = 1.0;
	multiway.RebuildChildren();
	RequireFailure([&] { multiway.Validate(); },
		"3d mesh generation supports at most two children; node 2 has 3");

	const double clearance_half_angle=10.0*std::acos(-1.0)/180.0;
	auto make_clearance_y=[clearance_half_angle](bool dense) {
		SwcGraph result;
		auto add=[&](int parent,double distance,double sign) {
			SwcNode node;
			node.parent=parent;
			node.position={distance*std::cos(clearance_half_angle),
				sign*distance*std::sin(clearance_half_angle),0.0};
			node.diameter=1.0;
			result.nodes.push_back(node);
			return static_cast<int>(result.nodes.size())-1;
		};
		result.nodes.resize(2);
		result.nodes[0].parent=-1;result.nodes[0].position={-5,0,0};result.nodes[0].diameter=1.0;
		result.nodes[1].parent=0;result.nodes[1].position={0,0,0};result.nodes[1].diameter=1.0;
		if(dense) {
			int parent=add(1,0.1,1.0);
			parent=add(parent,1.0,1.0);
			add(parent,8.0,1.0);
			parent=add(1,0.1,-1.0);
			parent=add(parent,1.0,-1.0);
			add(parent,8.0,-1.0);
		} else {
			add(1,8.0,1.0);
			add(1,8.0,-1.0);
		}
		result.RebuildChildren();
		result.Validate();
		return result;
	};
	MeshParameters clearance_parameters;
	clearance_parameters.segment_length=0.25;
	const auto sparse_clearance_y=SmoothSkeleton(make_clearance_y(false),clearance_parameters);
	const auto dense_clearance_y=SmoothSkeleton(make_clearance_y(true),clearance_parameters);
	auto first_child_clearance=[](const SwcGraph& value) {
		for(std::size_t i=0;i<value.nodes.size();++i) {
			if(!value.is_branch(static_cast<int>(i))) continue;
			const auto& branch=value.nodes[i];
			const auto& first=value.nodes.at(branch.children[0]);
			const auto& second=value.nodes.at(branch.children[1]);
			return std::array<double,2>{{Norm(first.position-branch.position),
				Norm(first.position-second.position)}};
		}
		throw std::runtime_error("clearance test graph has no bifurcation");
	};
	const auto sparse_clearance=first_child_clearance(sparse_clearance_y);
	const auto dense_clearance=first_child_clearance(dense_clearance_y);
	const double expected_angle_clearance=1.0/(2.0*std::sin(clearance_half_angle));
	Require(std::abs(sparse_clearance[0]-expected_angle_clearance)<1.0e-8,
		"bifurcation angle did not increase downstream clearance analytically");
	Require(sparse_clearance[1]>=1.0-1.0e-8,
		"angle-adaptive sibling rings still overlap");
	Require(std::abs(sparse_clearance[0]-dense_clearance[0])<1.0e-4,
		"junction clearance changed when the same centerline was densely sampled");

	const double acute_angle=30.0*std::acos(-1.0)/180.0;
	auto make_acute_asymmetric_y=[acute_angle](bool dense) {
		SwcGraph result;
		auto add=[&](int parent,const Vec3& position,double diameter) {
			SwcNode node;
			node.parent=parent;node.position=position;node.diameter=diameter;
			result.nodes.push_back(node);
			return static_cast<int>(result.nodes.size())-1;
		};
		const Vec3 parent_direction{std::cos(acute_angle),std::sin(acute_angle),0.0};
		const Vec3 second_direction{std::cos(-2.0*std::acos(-1.0)/3.0),
			std::sin(-2.0*std::acos(-1.0)/3.0),0.0};
		int parent=add(-1,parent_direction*10.0,1.0);
		if(dense) {
			parent=add(parent,parent_direction,1.0);
			parent=add(parent,parent_direction*0.1,1.0);
		}
		const int branch=add(parent,{0,0,0},1.0);
		int first=add(branch,{0.01,0,0},1.4);
		if(dense) first=add(first,{1,0,0},1.4);
		add(first,{10,0,0},1.4);
		int second=branch;
		if(dense) {
			second=add(second,second_direction*0.1,1.0);
			second=add(second,second_direction,1.0);
		}
		add(second,second_direction*10.0,1.0);
		result.RebuildChildren();result.Validate();
		return result;
	};
	auto arm_clearances=[](const SwcGraph& value) {
		for(std::size_t i=0;i<value.nodes.size();++i) {
			if(!value.is_branch(static_cast<int>(i))) continue;
			const auto& branch=value.nodes[i];
			return std::array<double,3>{{
				Norm(value.nodes.at(branch.parent).position-branch.position),
				Norm(value.nodes.at(branch.children[0]).position-branch.position),
				Norm(value.nodes.at(branch.children[1]).position-branch.position)}};
		}
		throw std::runtime_error("three-arm clearance test graph has no bifurcation");
	};
	const auto acute_sparse=arm_clearances(SmoothSkeleton(
		make_acute_asymmetric_y(false),clearance_parameters));
	const auto acute_dense=arm_clearances(SmoothSkeleton(
		make_acute_asymmetric_y(true),clearance_parameters));
	const double expected_parent_clearance=(0.5*std::cos(acute_angle)+0.7)
		/std::sin(acute_angle);
	const double expected_first_clearance=(0.7*std::cos(acute_angle)+0.5)
		/std::sin(acute_angle);
	Require(std::abs(acute_sparse[0]-expected_parent_clearance)<1.0e-8,
		"acute parent-child angle did not increase upstream clearance");
	Require(std::abs(acute_sparse[1]-expected_first_clearance)<1.0e-4,
		"asymmetric child radius did not produce an arm-specific clearance");
	Require(acute_sparse[2]>=2.1-1.0e-8,
		"arm-specific clearance reduced the existing downstream lower bound");
	for(std::size_t i=0;i<acute_sparse.size();++i)
		Require(std::abs(acute_sparse[i]-acute_dense[i])<1.0e-4,
			"three-arm clearance changed when collinear samples were added");
	auto coincident_arms=make_acute_asymmetric_y(false);
	coincident_arms.nodes[0].position={10,0,0};
	coincident_arms.RebuildChildren();coincident_arms.Validate();
	RequireFailure([&] { SmoothSkeleton(coincident_arms,clearance_parameters); },
		"coincident outward arm directions");

	SwcGraph y;
	y.nodes.resize(5);
	y.nodes[0].parent=-1;y.nodes[0].position={0,0,0};y.nodes[0].diameter=1.0;
	y.nodes[1].parent=0;y.nodes[1].position={2,0,0};y.nodes[1].diameter=1.0;
	y.nodes[2].parent=1;y.nodes[2].position={4,0,0};y.nodes[2].diameter=1.0;
	y.nodes[3].parent=2;y.nodes[3].position={6,2,0};y.nodes[3].diameter=0.8;
	y.nodes[4].parent=2;y.nodes[4].position={6,-2,0};y.nodes[4].diameter=0.8;
	y.RebuildChildren();y.Validate();
	MeshParameters y_parameters;
	y_parameters.segment_length=0.5;
	y_parameters.bifurcation_refinement=0.25;
	const auto y_diagnostics=AnalyzeSkeletonGeometry(y,y_parameters);
	Require(y_diagnostics.valid(),"well-spaced Y bifurcation failed geometry preflight");
	SwcGraph short_y=y;
	short_y.nodes[3].position={4.25,0.1,0};
	short_y.nodes[4].position={4.25,-0.1,0};
	const auto short_diagnostics=AnalyzeSkeletonGeometry(short_y,y_parameters);
	Require(!short_diagnostics.valid(),"short thick Y bifurcation passed geometry preflight");
	Require(short_diagnostics.errors.front().find("bifurcation node")!=std::string::npos,
		"pathological Y diagnostic omitted the node context");
	SwcGraph narrow_y=y;
	narrow_y.nodes[3].position={6.0,0.10,0};
	narrow_y.nodes[4].position={6.0,-0.10,0};
	Require(!AnalyzeSkeletonGeometry(narrow_y,y_parameters).valid(),
		"near-collinear Y bifurcation passed geometry preflight");
	SwcGraph asymmetric_y=y;
	asymmetric_y.nodes[4].diameter=0.05;
	Require(!AnalyzeSkeletonGeometry(asymmetric_y,y_parameters).valid(),
		"extreme junction radius ratio passed geometry preflight");
	// The same circle must have the same curvature with unequal arc spacing.
	for(const double last_angle : {0.4, 0.201}) {
		SwcGraph circle;
		circle.nodes.resize(3);
		const double angles[]={0.0,0.2,last_angle};
		for(int i=0;i<3;++i) {
			circle.nodes[i].parent=i-1;
			circle.nodes[i].position={10.0*std::cos(angles[i]),10.0*std::sin(angles[i]),0};
			circle.nodes[i].diameter=2.0;
		}
		circle.RebuildChildren();circle.Validate();
		const auto diagnostics=AnalyzeSkeletonGeometry(circle,y_parameters);
		Require(std::abs(diagnostics.node_curvature_radius_product[1]-0.1)<1.e-8,
			"circle curvature depends on adjacent sample spacing");
		Require(diagnostics.valid(),"gentle nonuniform circle failed preflight");
	}
	SwcGraph tight_bend;
	tight_bend.nodes.resize(3);
	tight_bend.nodes[0].parent=-1;tight_bend.nodes[0].position={0,0,0};
	tight_bend.nodes[1].parent=0;tight_bend.nodes[1].position={1,0,0};
	tight_bend.nodes[2].parent=1;tight_bend.nodes[2].position={1,0.1,0};
	for(auto& node:tight_bend.nodes) node.diameter=2.0;
	tight_bend.RebuildChildren();tight_bend.Validate();
	Require(!AnalyzeSkeletonGeometry(tight_bend,y_parameters).valid(),
		"curvature-radius singularity passed geometry preflight");
	tight_bend.nodes[2].position={0,0,0};
	Require(!AnalyzeSkeletonGeometry(tight_bend,y_parameters).valid(),
		"exact reversal passed geometry preflight");
	SwcGraph crossing;
	crossing.nodes.resize(4);
	crossing.nodes[0].parent=-1;crossing.nodes[0].position={-2,0,0};
	crossing.nodes[1].parent=0;crossing.nodes[1].position={2,0,0};
	crossing.nodes[2].parent=1;crossing.nodes[2].position={2,2,0};
	crossing.nodes[3].parent=2;crossing.nodes[3].position={-2,-2,0};
	for(auto& node:crossing.nodes) node.diameter=0.5;
	crossing.RebuildChildren();crossing.Validate();
	const auto crossing_diagnostics=AnalyzeSkeletonGeometry(crossing,y_parameters);
	Require(!crossing_diagnostics.collisions.empty(),"crossing centerline tubes were not diagnosed");
	Require(!crossing_diagnostics.warnings.empty(),"crossing centerline omitted its warning");
	const auto y_mesh=GenerateControlMesh(y,y_parameters,std::filesystem::path(argv[1]));
	Require(y_mesh.quality.bad_elements==0,"Y integration generated invalid elements");
	Require(y_mesh.surface_intersections.intersections==0,"Y integration self-intersected");
	SwcGraph nonplanar_y=y;
	nonplanar_y.nodes[3].position={6,2,1};
	nonplanar_y.nodes[4].position={6,-2,-0.25};
	nonplanar_y.RebuildChildren();nonplanar_y.Validate();
	const auto nonplanar_mesh=GenerateControlMesh(
		nonplanar_y,y_parameters,std::filesystem::path(argv[1]));
	Require(nonplanar_mesh.quality.bad_elements==0,
		"nonplanar Y integration generated invalid elements");
	const std::size_t child_terminal_offset=294+201;
	const Vec3 terminal_axis0=nonplanar_mesh.points.at(child_terminal_offset+1)
		-nonplanar_mesh.points.at(child_terminal_offset);
	const Vec3 terminal_axis1=nonplanar_mesh.points.at(child_terminal_offset+2)
		-nonplanar_mesh.points.at(child_terminal_offset);
	const Vec3 terminal_normal=Normalized(Cross(terminal_axis0,terminal_axis1),
		"nonplanar Y terminal normal");
	const Vec3 child_tangent=Normalized(nonplanar_y.nodes[3].position-nonplanar_y.nodes[2].position,
		"nonplanar Y child tangent");
	Require(std::abs(Dot(terminal_normal,child_tangent))>1.0-1.0e-12,
		"nonplanar bifurcation terminal is not perpendicular to its child tangent");
	const auto quality_path=std::filesystem::temp_directory_path()/"tubularflowiga-mesh-quality.json";
	WriteMeshQualityJson(y_mesh,y_parameters.minimum_scaled_jacobian,quality_path);
	{
		std::ifstream input(quality_path);
		const std::string contents((std::istreambuf_iterator<char>(input)),
			std::istreambuf_iterator<char>());
		Require(contents.find("\"surface_intersections\": 0")!=std::string::npos,
			"mesh quality report omitted surface-intersection result");
	}
	std::filesystem::remove(quality_path);

	SwcGraph pipe;
	pipe.nodes.resize(3);
	pipe.nodes[0].parent=-1; pipe.nodes[0].position={0,0,0}; pipe.nodes[0].diameter=1.0;
	pipe.nodes[1].parent=0; pipe.nodes[1].position={5,0,0}; pipe.nodes[1].diameter=1.0;
	pipe.nodes[2].parent=1; pipe.nodes[2].position={10,0,0}; pipe.nodes[2].diameter=1.0;
	pipe.RebuildChildren();
	MeshParameters parameters;
	parameters.segment_length=0.5;
	const auto mesh=GenerateControlMesh(pipe,parameters,std::filesystem::path(argv[1]));
	Require(mesh.points.size()==2211, "pipe integration point count mismatch");
	Require(mesh.elements.size()==1800, "pipe integration element count mismatch");
	Require(mesh.quality.bad_elements==0, "pipe integration generated invalid elements");

	// Generated templates must work without any predefined template files.
	for (double size : {1.0,0.5,0.25,0.125}) {
		const auto generated=GenerateCircularTemplates(size);
		const int n=generated.core_divisions;
		const auto midpoint=generated.circle[n*(n+1)+n/2];
		const auto corner=generated.circle[n*(n+1)+n];
		Require(std::abs(midpoint.y-0.70)<1e-12 && std::abs(corner.x-0.55)<1e-12
			&& std::abs(corner.y-0.55)<1e-12,"generated core did not bow its sides and pull in corners");
		for(std::size_t k=0;k<generated.circle.size();++k) {
			const auto& p=generated.circle[k];
			const auto& rotated=generated.circle[generated.quarter_turn_nodes[1][k]];
			Require(Norm(rotated-Vec3{-p.y,p.x,0})<1e-12,"bowed core lost quarter-turn symmetry");
		}

		for (int node:generated.boundary_circle)
			Require(std::abs(Norm(generated.circle[node])-1.0)<1e-12,"generated disk boundary is not radius 1");
		for (const auto& rotation:generated.quarter_turn_nodes)
			Require(rotation.size()==generated.circle.size(),"generated disk rotation is incomplete");
		const auto generated_pipe=[&] {
			auto settings=parameters;settings.cross_section_size=size;
			return GenerateControlMesh(pipe,settings,"/nonexistent/templates",settings.minimum_scaled_jacobian);
		}();
		Require(generated_pipe.elements.size()==10*generated.circle_faces.size(),"generated tube resolution mismatch");
		Require(generated_pipe.quality.bad_elements==0,"generated tube contains invalid elements");
		for (const auto* skeleton:{&y,&nonplanar_y}) {
			auto settings=y_parameters;settings.cross_section_size=size;
			const auto generated_y=GenerateControlMesh(*skeleton,settings,"/nonexistent/templates",settings.minimum_scaled_jacobian);
			Require(generated_y.quality.bad_elements==0,"generated bifurcation contains invalid elements");
			Require(generated_y.surface_intersections.intersections==0,"generated bifurcation self-intersects");
		}
	}
	// Successive junctions exercise the node permutations used for large frame twists.
	for(double degrees : {-120.0,-60.0,-20.0,0.0,20.0,60.0,120.0,180.0}) {
		SwcGraph chain;
		auto add=[&](int parent,Vec3 position,double diameter) {
			SwcNode node;node.parent=parent;node.position=position;node.diameter=diameter;
			chain.nodes.push_back(node);return static_cast<int>(chain.nodes.size())-1;
		};
		int root=add(-1,{-6,0,0},1.0);
		int upstream=add(root,{-2,0,0},1.0);
		int first=add(upstream,{0,0,0},1.0);
		int arm=add(first,{2,2,0},0.8);
		arm=add(arm,{6,6,0},0.8);
		int second=add(arm,{8,8,0},0.8);
		const double theta=degrees*std::acos(-1.0)/180.0;
		const double c=std::sqrt(0.5);
		const Vec3 tangent{c,c,0}, transverse{-c*std::cos(theta),c*std::cos(theta),std::sin(theta)};
		for(double sign : {-1.0,1.0}) {
			const Vec3 direction=tangent+transverse*sign;
			int child=add(second,Vec3{8,8,0}+direction*2.0,0.6);
			add(child,Vec3{8,8,0}+direction*6.0,0.6);
		}
		int other=add(first,{2,-2,0},0.8);
		add(other,{6,-6,0},0.8);
		chain.RebuildChildren();chain.Validate();
		for(double size : {0.5,0.25}) {
			auto settings=y_parameters;settings.cross_section_size=size;
			const auto smooth_chain=SmoothSkeleton(chain,settings);
			const auto generated_chain=GenerateControlMesh(smooth_chain,settings,"/nonexistent/templates",settings.minimum_scaled_jacobian);
			Require(generated_chain.quality.bad_elements==0,"generated successive bifurcations contain invalid elements");
			Require(generated_chain.surface_intersections.intersections==0,"generated successive bifurcations self-intersect");
		}
	}
	{
		// Inlet, split, two channels, merge, outlet: both channels are outgoing
		// arms of their junctions, so each is opened into a welded seam and the
		// outlet becomes a second root.
		const auto loop_path=std::filesystem::temp_directory_path()/"tubularflowiga-loop-skeleton.obj";
		{
			std::ofstream output(loop_path);
			int vertices=0;
			auto vertex=[&](double x,double y) { output<<"v "<<x<<' '<<y<<" 0 0.5 0 0\n"; return ++vertices; };
			auto line=[&](int a,int b) { output<<"l "<<a<<' '<<b<<'\n'; };
			int previous=vertex(-10,0);
			for(int x=-9;x<=0;++x) { const int next=vertex(x,0); line(previous,next); previous=next; }
			const int split=previous;
			int merge=-1;
			for(double sign : {1.0,-1.0}) {
				previous=split;
				for(const auto& p : std::vector<std::pair<double,double>>{
						{1,1},{2,2},{3,2.6},{4,2.9},{5,3},{6,2.9},{7,2.6},{8,2},{9,1}}) {
					const int next=vertex(p.first,sign*p.second); line(previous,next); previous=next;
				}
				if(merge<0) merge=vertex(10,0);
				line(previous,merge);
			}
			previous=merge;
			for(int x=11;x<=20;++x) { const int next=vertex(x,0); line(previous,next); previous=next; }
		}
		const auto loop=SwcGraph::Read(loop_path);
		Require(loop.roots().size()==2,"opened loop does not root both ports");
		Require(loop.nodes[loop.root()].position.x==-10.0,"opened loop does not keep the inlet as first root");
		const auto seams=loop.SeamPartners();
		Require(std::count_if(seams.begin(),seams.end(),[](int p) { return p>=0; })==4,
			"opened loop does not have two seams");
		const auto loop_normalized=std::filesystem::temp_directory_path()/"tubularflowiga-loop-normalized.swc";
		loop.WriteNormalized(loop_normalized);
		Require(SwcGraph::Read(loop_normalized).roots().size()==2,"opened loop SWC round trip failed");
		std::filesystem::remove(loop_normalized);
		std::filesystem::remove(loop_path);
		SwcGraph disconnected=loop;
		for(std::size_t i=0;i<seams.size();++i) if(seams[i]>=0) disconnected.nodes[i].position.z+=static_cast<double>(i);
		RequireFailure([&] { disconnected.Validate(); },"not joined by loop seams");

		auto settings=y_parameters;settings.cross_section_size=0.5;
		const auto loop_mesh=GenerateControlMesh(SmoothSkeleton(loop,settings),settings,"/nonexistent/templates",
			settings.minimum_scaled_jacobian);
		Require(loop_mesh.quality.bad_elements==0,"opened loop mesh contains invalid elements");
		Require(loop_mesh.surface_intersections.intersections==0,"opened loop mesh self-intersects");
		Require(*std::max_element(loop_mesh.labels.begin(),loop_mesh.labels.end())==2,
			"opened loop seams were labelled as ports");
		std::vector<char> used(loop_mesh.points.size(),0);
		for(const auto& element:loop_mesh.elements) for(int point:element) used.at(point)=1;
		Require(std::find(used.begin(),used.end(),0)==used.end(),"opened loop weld left unused points");
	}
	Require(GenerateCircularTemplates(0.25).circle_faces.size()>GenerateCircularTemplates(0.5).circle_faces.size(),
		"smaller requested size did not refine the disk");
	RequireFailure([] { GenerateCircularTemplates(0.0); },"target size");
	RequireFailure([] { GenerateCircularTemplates(1e-10); },"target size");
	RequireFailure([] { GenerateCircularTemplates(std::nan("")); },"target size");

	std::cout << "mesh_core_test: PASS\n";
	return 0;
}
