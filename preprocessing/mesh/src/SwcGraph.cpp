#include "SwcGraph.hpp"
#include "BSpline.hpp"
#include "RadiusAnnotatedObj.hpp"
#include "SkeletonOutput.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace tubular {
namespace {

// Opens the cycles of an OBJ centerline into trees the mesher can build.
// Every junction takes as its parent the arm opposite its two closest arms
// (its trunk), the orientation the bifurcation template is built for. A chain
// that both of its junctions treat as an outgoing arm is split at its middle
// vertex into two terminals with identical position and radius, which
// GenerateControlMesh welds back together (SeamPartners). A port that its
// junction treats as the trunk becomes an additional root; the inferred inlet
// is always a root and is stored first.
SwcGraph OpenObjCycles(const iga::RadiusAnnotatedObjTree& input)
{
	const int count=static_cast<int>(input.nodes.size());
	auto position=[&](int node) {
		const auto& p=input.nodes[node].position;
		return Vec3{p[0],p[1],p[2]};
	};
	std::vector<std::vector<int>> adjacency(count);
	for(const auto& edge:input.edges) {
		adjacency[edge.first].push_back(edge.second);
		adjacency[edge.second].push_back(edge.first);
	}
	auto is_key=[&](int node) { return adjacency[node].size()!=2; };
	if(std::none_of(adjacency.begin(),adjacency.end(),[](const auto& row) { return row.size()!=2; }))
		throw std::runtime_error("radius-annotated OBJ skeleton is a closed ring without ports");

	struct Chain { std::vector<int> nodes; double length=0.0; };
	std::vector<Chain> chains;
	std::vector<std::vector<int>> walked(count);
	for(int start=0;start<count;++start) {
		if(!is_key(start)) continue;
		for(int next:adjacency[start]) {
			if(std::find(walked[start].begin(),walked[start].end(),next)!=walked[start].end()) continue;
			Chain chain;
			chain.nodes={start,next};
			while(!is_key(chain.nodes.back())) {
				const auto& row=adjacency[chain.nodes.back()];
				chain.nodes.push_back(row[0]==chain.nodes[chain.nodes.size()-2]?row[1]:row[0]);
			}
			walked[start].push_back(next);
			walked[chain.nodes.back()].push_back(chain.nodes[chain.nodes.size()-2]);
			for(std::size_t i=1;i<chain.nodes.size();++i)
				chain.length+=Norm(position(chain.nodes[i])-position(chain.nodes[i-1]));
			chains.push_back(std::move(chain));
		}
	}

	// Arms of each key node as (chain, starts at this node).
	std::vector<std::vector<std::pair<int,bool>>> arms(count);
	for(std::size_t c=0;c<chains.size();++c) {
		arms[chains[c].nodes.front()].push_back({static_cast<int>(c),true});
		arms[chains[c].nodes.back()].push_back({static_cast<int>(c),false});
	}
	auto arm_direction=[&](const Chain& chain,bool at_start,double distance) {
		std::vector<int> path=chain.nodes;
		if(!at_start) std::reverse(path.begin(),path.end());
		double traversed=0.0;
		for(std::size_t i=1;i<path.size();++i) {
			const Vec3 a=position(path[i-1]), b=position(path[i]);
			const double segment=Norm(b-a);
			if(traversed+segment>=distance)
				return a+(b-a)*((distance-traversed)/segment)-position(path.front());
			traversed+=segment;
		}
		return position(path.back())-position(path.front());
	};
	std::vector<int> trunk(count,-1);
	for(int node=0;node<count;++node) {
		if(arms[node].size()<3) continue;
		if(arms[node].size()>3)
			throw std::runtime_error("centerline loop junction "+std::to_string(node+1)+" has more than three arms");
		std::array<Vec3,3> directions;
		for(int k=0;k<3;++k) {
			const auto& chain=chains[arms[node][k].first];
			directions[k]=Normalized(arm_direction(chain,arms[node][k].second,
				std::min(0.5*chain.length,2.0*input.nodes[node].radius)),"centerline loop arm direction");
		}
		double closest=-2.0;
		for(int k=0;k<3;++k) {
			const double cosine=Dot(directions[(k+1)%3],directions[(k+2)%3]);
			if(cosine>closest) { closest=cosine; trunk[node]=k; }
		}
	}
	{
		const auto inlet_arm=arms[input.root].front();
		const auto& chain=chains[inlet_arm.first];
		const int junction=inlet_arm.second?chain.nodes.back():chain.nodes.front();
		if(arms[junction].size()==3)
			for(int k=0;k<3;++k)
				if(arms[junction][k]==std::make_pair(inlet_arm.first,!inlet_arm.second)) trunk[junction]=k;
	}
	// 1: the chain is its end junction's trunk, 0: an outgoing arm, -1: a port.
	auto role=[&](int c,bool at_start) {
		const int node=at_start?chains[c].nodes.front():chains[c].nodes.back();
		if(arms[node].size()==1) return -1;
		for(int k=0;k<3;++k)
			if(arms[node][k]==std::make_pair(c,at_start)) return k==trunk[node]?1:0;
		throw std::runtime_error("internal centerline loop arm lookup failed");
	};

	std::vector<int> parent(count,-1);
	std::vector<std::array<double,4>> extra;
	auto link=[&](const std::vector<int>& path) {
		for(std::size_t i=1;i<path.size();++i) parent[path[i]]=path[i-1];
	};
	for(std::size_t c=0;c<chains.size();++c) {
		const auto& nodes=chains[c].nodes;
		const std::string name=std::to_string(nodes.front()+1)+"->"+std::to_string(nodes.back()+1);
		const int first=role(static_cast<int>(c),true), last=role(static_cast<int>(c),false);
		if(first==1&&last==1)
			throw std::runtime_error("cannot orient centerline loop: chain "+name+" is the trunk of both junctions");
		if(first==0&&last==0) {
			if(nodes.size()<5)
				throw std::runtime_error("cannot open centerline loop at chain "+name
					+": it needs at least three interior vertices");
			const std::size_t middle=nodes.size()/2;
			const int copy=count+static_cast<int>(extra.size());
			const auto& source=input.nodes[nodes[middle]];
			extra.push_back({{source.position[0],source.position[1],source.position[2],source.radius}});
			parent.push_back(-1);
			link(std::vector<int>(nodes.begin(),nodes.begin()+middle+1));
			std::vector<int> back(nodes.rbegin(),nodes.rend()-middle);
			back.back()=copy;
			link(back);
		} else if(first==1||last==0) {
			link(std::vector<int>(nodes.rbegin(),nodes.rend()));
		} else {
			link(nodes);
		}
	}

	const int total=count+static_cast<int>(extra.size());
	std::vector<std::vector<int>> children(total);
	for(int node=0;node<total;++node) if(parent[node]>=0) children[parent[node]].push_back(node);
	std::vector<int> order{input.root};
	for(int node=0;node<total;++node) if(node!=input.root) order.push_back(node);
	std::vector<char> reached(total,0);
	int roots=0;
	for(int node:order) {
		if(parent[node]>=0) continue;
		++roots;
		std::vector<int> pending{node};
		while(!pending.empty()) {
			const int current=pending.back();
			pending.pop_back();
			reached[current]=1;
			for(int child:children[current]) pending.push_back(child);
		}
	}
	if(std::find(reached.begin(),reached.end(),0)!=reached.end())
		throw std::runtime_error("cannot orient centerline loop: junction trunks form a closed directed cycle");

	std::vector<int> index(total);
	for(int i=0;i<total;++i) index[order[i]]=i;
	SwcGraph graph;
	graph.nodes.resize(total);
	for(int old=0;old<total;++old) {
		auto& target=graph.nodes[index[old]];
		target.id=old+1;
		if(old<count) {
			target.position=position(old);
			target.diameter=2.0*input.nodes[old].radius;
		} else {
			const auto& source=extra[old-count];
			target.position={source[0],source[1],source[2]};
			target.diameter=2.0*source[3];
		}
		target.parent=parent[old]<0?-1:index[parent[old]];
	}
	std::cout<<"opened_centerline_loops="<<extra.size()<<" roots="<<roots<<'\n';
	return graph;
}

} // namespace

MeshParameters MeshParameters::Read(const std::filesystem::path& path)
{
	std::ifstream input(path);
	if (!input) throw std::runtime_error("cannot open mesh parameters: "+path.string());
	MeshParameters result;
	std::string noise_name, bifurcation_name, smoothing_name, segment_name, refinement_name;
	if (!(input >> noise_name >> result.noise_iterations)
		|| !(input >> bifurcation_name >> result.bifurcation_smoothing)
		|| !(input >> smoothing_name >> result.noise_smoothing)
		|| !(input >> segment_name >> result.segment_length)
		|| !(input >> refinement_name >> result.bifurcation_refinement))
		throw std::runtime_error("mesh parameter file must contain five name/value pairs");
	if (noise_name != "n_noisesmooth" || bifurcation_name != "ratio_bifur_node"
		|| smoothing_name != "ratio_noisesmooth" || segment_name != "seg_length"
		|| refinement_name != "ratio_refine")
		throw std::runtime_error("legacy mesh parameter names or order are invalid");
	std::string extra;
	if (input >> extra) throw std::runtime_error("legacy mesh parameter file contains unexpected data");
	result.max_spacing_over_diameter = 1.1;
	result.minimum_scaled_jacobian = 1.0e-3;
	result.junction_optimization_iterations = 0;
	result.check_self_intersection = true;
	result.Validate();
	return result;
}

void MeshParameters::Validate() const
{
	if (!std::isfinite(cross_section_size) || cross_section_size < 0.0
		|| (cross_section_size > 0.0 && (cross_section_size < 1.0/128.0 || cross_section_size > 1.0)))
		throw std::runtime_error("cross-section target size must be zero (legacy) or in [1/128,1]");
	if (noise_iterations < 0)
		throw std::runtime_error("noise iterations must be non-negative");
	if (!std::isfinite(bifurcation_smoothing) || bifurcation_smoothing < 0.0 || bifurcation_smoothing > 1.0)
		throw std::runtime_error("bifurcation smoothing ratio must be in [0,1]");
	if (!std::isfinite(noise_smoothing) || noise_smoothing < 0.0 || noise_smoothing > 1.0)
		throw std::runtime_error("noise smoothing ratio must be in [0,1]");
	if (!std::isfinite(segment_length) || segment_length <= 0.0)
		throw std::runtime_error("segment length must be positive");
	if (!std::isfinite(max_spacing_over_diameter) || max_spacing_over_diameter <= 0.0
		|| !std::isfinite(max_turn_degrees) || max_turn_degrees <= 0.0 || max_turn_degrees > 90.0
		|| !std::isfinite(max_diameter_change_fraction) || max_diameter_change_fraction <= 0.0
		|| max_diameter_change_fraction > 1.0
		|| !std::isfinite(maximum_curvature_radius_product)
		|| maximum_curvature_radius_product <= 0.0 || maximum_curvature_radius_product >= 1.0)
		throw std::runtime_error("adaptive centerline controls are invalid");
	if (!std::isfinite(bifurcation_refinement) || bifurcation_refinement < 0.0)
		throw std::runtime_error("bifurcation refinement ratio must be non-negative");
	if (!std::isfinite(upstream_clearance_over_diameter) || upstream_clearance_over_diameter <= 0.0
		|| !std::isfinite(downstream_clearance_over_diameter) || downstream_clearance_over_diameter <= 0.0
		|| !std::isfinite(minimum_bifurcation_angle_degrees)
		|| minimum_bifurcation_angle_degrees <= 0.0 || minimum_bifurcation_angle_degrees >= 90.0
		|| !std::isfinite(maximum_junction_radius_ratio) || maximum_junction_radius_ratio < 1.0
		|| junction_optimization_iterations < 0 || junction_optimization_iterations > 1000)
		throw std::runtime_error("junction controls are invalid");
	if (!std::isfinite(minimum_scaled_jacobian) || minimum_scaled_jacobian <= 0.0
		|| minimum_scaled_jacobian > 1.0 || !std::isfinite(collision_safety_factor)
		|| collision_safety_factor <= 0.0)
		throw std::runtime_error("mesh quality controls are invalid");
}

SwcGraph SwcGraph::Read(const std::filesystem::path& path)
{
	if (iga::IsRadiusAnnotatedObjPath(path)) {
		const auto input = iga::ReadRadiusAnnotatedObj(path, 0, true);
		if (input.has_cycles) {
			auto graph = OpenObjCycles(input);
			graph.RebuildChildren();
			graph.Validate();
			return graph;
		}
		SwcGraph graph;
		graph.nodes.resize(input.nodes.size());
		for (std::size_t i = 0; i < input.nodes.size(); ++i) {
			const auto& source = input.nodes[i];
			auto& target = graph.nodes[i];
			target.id = source.id;
			target.type = 2;
			target.position = {source.position[0], source.position[1], source.position[2]};
			target.diameter = 2.0*source.radius;
			target.parent = source.parent;
		}
		graph.RebuildChildren();
		graph.Validate();
		return graph;
	}
	std::ifstream input(path);
	if (!input) throw std::runtime_error("cannot open SWC file: "+path.string());
	struct Raw { int id; int type; Vec3 p; double radius; int parent; };
	std::vector<Raw> raw;
	std::unordered_map<int,Vec3> spline_tangents;
	std::string line;
	int line_number = 0;
	while (std::getline(input, line)) {
		++line_number;
		const auto first = line.find_first_not_of(" \t\r");
		if (first == std::string::npos) continue;
		if(line.compare(first,20,"# tubular_tangent_v1")==0) {
			std::istringstream metadata(line.substr(first+20));
			int id; Vec3 tangent; std::string extra;
			if(!(metadata>>id>>tangent.x>>tangent.y>>tangent.z) || (metadata>>extra)
				|| id<=0 || !IsFinite(tangent) || std::abs(Norm(tangent)-1.0)>1.e-8
				|| !spline_tangents.emplace(id,tangent).second)
				throw std::runtime_error("invalid or duplicate B-spline tangent metadata");
			continue;
		}
		if(line[first]=='#') continue;
		std::istringstream row(line);
		Raw value;
		if (!(row >> value.id >> value.type >> value.p.x >> value.p.y >> value.p.z >> value.radius >> value.parent))
			throw std::runtime_error(path.string()+":"+std::to_string(line_number)
				+": expected seven SWC columns");
		std::string extra;
		if (row >> extra) throw std::runtime_error(path.string()+":"+std::to_string(line_number)
			+": unexpected SWC column");
		if (value.id <= 0 || (value.parent != -1 && value.parent <= 0)
			|| !IsFinite(value.p) || !std::isfinite(value.radius) || value.radius <= 0.0)
			throw std::runtime_error(path.string()+":"+std::to_string(line_number)
				+": invalid SWC node values at id "+std::to_string(value.id));
		raw.push_back(value);
	}
	if (raw.empty()) throw std::runtime_error("SWC file contains no nodes");
	std::unordered_map<int,int> index;
	for (std::size_t i=0; i<raw.size(); ++i) {
		if (!index.emplace(raw[i].id, static_cast<int>(i)).second)
			throw std::runtime_error("duplicate SWC id "+std::to_string(raw[i].id));
	}
	SwcGraph graph;
	graph.nodes.resize(raw.size());
	for (std::size_t i=0; i<raw.size(); ++i) {
		auto& node = graph.nodes[i];
		node.id = raw[i].id;
		node.type = raw[i].type;
		node.position = raw[i].p;
		node.diameter = 2.0*raw[i].radius;
		if (raw[i].parent >= 0) {
			const auto found = index.find(raw[i].parent);
			if (found == index.end())
				throw std::runtime_error("SWC parent id not found: "+std::to_string(raw[i].parent));
			node.parent = found->second;
		}
	}
	graph.RebuildChildren();
	graph.Validate();
	if(!spline_tangents.empty()) {
		for(const auto& item:spline_tangents) {
			const auto found=index.find(item.first);
			if(found==index.end() || graph.is_branch(found->second))
				throw std::runtime_error("B-spline tangent metadata has unknown or junction node");
			graph.nodes[found->second].spline_tangent=item.second;
		}
		for(std::size_t i=0;i<graph.nodes.size();++i)
			if(!graph.is_branch(static_cast<int>(i)) && Norm(graph.nodes[i].spline_tangent)==0.0)
				throw std::runtime_error("incomplete B-spline tangent metadata");
	}
	return graph;
}

void SwcGraph::Write(const std::filesystem::path& path) const
{
	std::ofstream output(path);
	if (!output) throw std::runtime_error("cannot write SWC file: "+path.string());
	output << "# TubularFlowIGA smoothed skeleton\n"
		<< "# id type x y z radius parent\n";
	output << std::setprecision(17);
	for(std::size_t i=0;i<nodes.size();++i) {
		const auto& v=nodes[i].spline_tangent;
		if(Norm(v)>0.0)
			output<<"# tubular_tangent_v1 "<<i+1<<' '<<v.x<<' '<<v.y<<' '<<v.z<<'\n';
	}
	output << std::fixed << std::setprecision(8);
	for (std::size_t i=0; i<nodes.size(); ++i) {
		const auto& n = nodes[i];
		output << i+1 << ' ' << 2 << ' ' << n.position.x << ' ' << n.position.y << ' '
			<< n.position.z << ' ' << n.diameter/2.0 << ' '
			<< (n.parent < 0 ? -1 : n.parent+1) << '\n';
	}
}

namespace {

std::vector<iga::SkeletonOutputNode> SkeletonOutputNodes(const SwcGraph& graph)
{
	std::vector<iga::SkeletonOutputNode> result(graph.nodes.size());
	for (std::size_t i = 0; i < graph.nodes.size(); ++i) {
		const auto& source = graph.nodes[i];
		auto& target = result[i];
		target.id = source.id > 0 ? source.id : static_cast<int>(i)+1;
		target.type = source.type;
		target.position = {{source.position.x, source.position.y, source.position.z}};
		target.radius = source.diameter/2.0;
		target.parent_id = source.parent < 0 ? -1
			: (graph.nodes[static_cast<std::size_t>(source.parent)].id > 0
				? graph.nodes[static_cast<std::size_t>(source.parent)].id : source.parent+1);
	}
	return result;
}

}

void SwcGraph::WriteNormalized(const std::filesystem::path& path) const
{
	Validate();
	iga::WriteNormalizedSkeletonSwc(path, SkeletonOutputNodes(*this), true);
}

void SwcGraph::WriteVisualizationVtp(const std::filesystem::path& path) const
{
	Validate();
	iga::WriteSkeletonVtp(path, SkeletonOutputNodes(*this), true);
}

void SwcGraph::RebuildChildren()
{
	for (auto& node : nodes) node.children.clear();
	for (std::size_t i=0; i<nodes.size(); ++i)
		if (nodes[i].parent >= 0) nodes.at(nodes[i].parent).children.push_back(static_cast<int>(i));
	for (auto& node : nodes) std::sort(node.children.begin(), node.children.end());
}

int SwcGraph::root() const
{
	return roots().front();
}

std::vector<int> SwcGraph::roots() const
{
	std::vector<int> result;
	for (std::size_t i=0; i<nodes.size(); ++i)
		if (nodes[i].parent < 0) result.push_back(static_cast<int>(i));
	if (result.empty()) throw std::runtime_error("SWC graph has no root");
	return result;
}

void SwcGraph::Validate() const
{
	const auto root_indices = roots();
	std::vector<int> state(nodes.size(), 0);
	std::function<void(int)> visit = [&](int i) {
		if (state[i] == 1) throw std::runtime_error("SWC graph contains a cycle");
		if (state[i] == 2) return;
		state[i] = 1;
		if (nodes[i].children.size() > 2)
			throw std::runtime_error("3d mesh generation supports at most two children; node "
				+std::to_string(nodes[i].id > 0 ? nodes[i].id : static_cast<int>(i)+1)
				+" has "+std::to_string(nodes[i].children.size()));
		if (!IsFinite(nodes[i].position) || !std::isfinite(nodes[i].diameter) || nodes[i].diameter <= 0.0)
			throw std::runtime_error("invalid geometry at SWC node "
				+std::to_string(nodes[i].id > 0 ? nodes[i].id : static_cast<int>(i)+1));
		if (nodes[i].parent >= 0
			&& !(Norm(nodes[i].position-nodes[static_cast<std::size_t>(nodes[i].parent)].position) > 0.0))
			throw std::runtime_error("zero-length segment at SWC node "
				+std::to_string(nodes[i].id > 0 ? nodes[i].id : static_cast<int>(i)+1));
		for (int child : nodes[i].children) visit(child);
		state[i] = 2;
	};
	for (int root_index : root_indices) visit(root_index);
	if (std::find(state.begin(), state.end(), 0) != state.end())
		throw std::runtime_error("SWC graph contains nodes disconnected from the root");
	if (root_indices.size() == 1) return;
	// Several trees are accepted only when loop seams join them into one network.
	std::vector<int> tree(nodes.size(), -1);
	for (std::size_t r=0; r<root_indices.size(); ++r) {
		std::vector<int> pending{root_indices[r]};
		while (!pending.empty()) {
			const int node = pending.back();
			pending.pop_back();
			tree[node] = static_cast<int>(r);
			for (int child : nodes[node].children) pending.push_back(child);
		}
	}
	std::vector<int> set(root_indices.size());
	std::iota(set.begin(), set.end(), 0);
	std::function<int(int)> find = [&](int r) { return set[r] == r ? r : set[r] = find(set[r]); };
	const auto partner = SeamPartners();
	for (std::size_t i=0; i<nodes.size(); ++i)
		if (partner[i] >= 0) set[find(tree[i])] = find(tree[partner[i]]);
	for (std::size_t r=1; r<root_indices.size(); ++r)
		if (find(static_cast<int>(r)) != find(0))
			throw std::runtime_error("SWC graph has multiple roots that are not joined by loop seams");
}

std::vector<std::vector<int>> SwcGraph::Sections() const
{
	std::vector<std::vector<int>> result;
	std::function<void(int)> visit = [&](int start) {
		for (int child : nodes[start].children) {
			std::vector<int> path{start, child};
			int current = child;
			while (nodes[current].children.size() == 1) {
				current = nodes[current].children.front();
				path.push_back(current);
			}
			result.push_back(path);
			if (!nodes[current].children.empty()) visit(current);
		}
	};
	for (int root_index : roots()) visit(root_index);
	if (result.empty()) throw std::runtime_error("SWC graph contains no section");
	return result;
}

std::vector<int> SwcGraph::SeamPartners() const
{
	std::vector<int> partner(nodes.size(), -1);
	std::vector<int> terminals;
	for (std::size_t i=0; i<nodes.size(); ++i)
		if (!is_root(static_cast<int>(i)) && is_terminal(static_cast<int>(i)))
			terminals.push_back(static_cast<int>(i));
	for (std::size_t a=0; a<terminals.size(); ++a) for (std::size_t b=a+1; b<terminals.size(); ++b) {
		const auto& first = nodes[terminals[a]];
		const auto& second = nodes[terminals[b]];
		// SWC files store eight decimals, so both halves of a seam read back
		// within that quantization of each other.
		if (Norm(first.position-second.position) > 1.0e-6*std::max(first.diameter, second.diameter)) continue;
		if (partner[terminals[a]] >= 0 || partner[terminals[b]] >= 0)
			throw std::runtime_error("more than two centerline terminals share a position");
		partner[terminals[a]] = terminals[b];
		partner[terminals[b]] = terminals[a];
	}
	return partner;
}

namespace {

struct SectionProbe
{
	Vec3 direction;
	double diameter = 0.0;
};

SectionProbe ProbeSection(
	const SwcGraph& graph,
	const std::vector<int>& section,
	double distance,
	bool from_start)
{
	if(section.size()<2 || !std::isfinite(distance) || distance<=0.0)
		throw std::runtime_error("invalid section-clearance probe");
	const int anchor=from_start?section.front():section.back();
	double traversed=0.0;
	for(std::size_t step=1;step<section.size();++step) {
		const std::size_t previous_position=from_start?step-1:section.size()-step;
		const std::size_t next_position=from_start?step:section.size()-step-1;
		const auto& previous=graph.nodes.at(section[previous_position]);
		const auto& next=graph.nodes.at(section[next_position]);
		const double segment=Norm(next.position-previous.position);
		if(traversed+segment>=distance) {
			const double alpha=(distance-traversed)/segment;
			const Vec3 point=previous.position+(next.position-previous.position)*alpha;
			const double log_diameter=(1.0-alpha)*std::log(previous.diameter)
				+alpha*std::log(next.diameter);
			return {point-graph.nodes.at(anchor).position,std::exp(log_diameter)};
		}
		traversed+=segment;
	}
	const int terminal=from_start?section.back():section.front();
	return {graph.nodes.at(terminal).position-graph.nodes.at(anchor).position,
		graph.nodes.at(terminal).diameter};
}

const std::vector<int>& ChildSection(
	const std::vector<std::vector<int>>& sections,
	int branch,
	int child)
{
	for(const auto& section:sections)
		if(section.size()>=2 && section.front()==branch && section[1]==child) return section;
	throw std::runtime_error("cannot find bifurcation child section");
}

const std::vector<int>& ParentSection(
	const std::vector<std::vector<int>>& sections,
	int branch)
{
	for(const auto& section:sections)
		if(section.size()>=2 && section.back()==branch) return section;
	throw std::runtime_error("cannot find bifurcation parent section");
}

double DiameterScaledClearance(
	const SwcGraph& graph,
	const std::vector<int>& section,
	double factor,
	bool from_start)
{
	const int anchor=from_start?section.front():section.back();
	const double initial=factor*graph.nodes.at(anchor).diameter;
	const auto probe=ProbeSection(graph,section,initial,from_start);
	return factor*std::max(graph.nodes.at(anchor).diameter,probe.diameter);
}

struct JunctionClearances
{
	std::vector<double> upstream;
	std::vector<double> downstream;
};

struct JunctionArm
{
	const std::vector<int>* section = nullptr;
	bool from_start = false;
	double base = 0.0;
	double clearance = 0.0;
};

double AcutePairwiseClearance(
	double radius,
	double other_radius,
	const Vec3& direction,
	const Vec3& other_direction,
	double safety_factor,
	const std::string& context)
{
	const double cosine=ClampUnit(Dot(direction,other_direction));
	// Opposing arms separate as they leave the junction. Applying the legacy
	// formula there is both unnecessary and singular for a straight taper.
	if(cosine<=0.0) return 0.0;
	const double sine=std::sqrt(std::max(0.0,1.0-cosine*cosine));
	if(sine<=1.0e-12)
		throw std::runtime_error(context+": coincident outward arm directions");
	const double result=safety_factor*(radius*cosine+other_radius)/sine;
	if(!std::isfinite(result)||result<0.0)
		throw std::runtime_error(context+": invalid pairwise arm clearance");
	return result;
}

JunctionClearances ComputeJunctionClearances(
	const SwcGraph& graph,
	const std::vector<std::vector<int>>& sections,
	const std::vector<int>& branches,
	const MeshParameters& parameters)
{
	JunctionClearances result;
	result.upstream.assign(graph.nodes.size(),0.0);
	result.downstream.assign(graph.nodes.size(),0.0);
	for(int branch:branches) {
		const auto& junction=graph.nodes.at(branch);
		const auto& first=ChildSection(sections,branch,junction.children[0]);
		const auto& second=ChildSection(sections,branch,junction.children[1]);
		const double first_base=DiameterScaledClearance(graph,first,
			parameters.downstream_clearance_over_diameter,true);
		const double second_base=DiameterScaledClearance(graph,second,
			parameters.downstream_clearance_over_diameter,true);
		const double common_base=std::max(first_base,second_base);
		std::vector<JunctionArm> arms;
		int parent_arm=-1;
		if(junction.parent>=0) {
			const auto& parent=ParentSection(sections,branch);
			const double parent_base=DiameterScaledClearance(graph,parent,
				parameters.upstream_clearance_over_diameter,false);
			parent_arm=static_cast<int>(arms.size());
			arms.push_back({&parent,false,parent_base,parent_base});
		}
		const int first_arm=static_cast<int>(arms.size());
		arms.push_back({&first,true,common_base,common_base});
		const int second_arm=static_cast<int>(arms.size());
		arms.push_back({&second,true,common_base,common_base});
		const int node_id=junction.id>0?junction.id:branch+1;
		const std::string context="bifurcation node "+std::to_string(node_id);

		bool converged=false;
		for(int iteration=0;iteration<32;++iteration) {
			std::vector<Vec3> directions;
			std::vector<double> radii;
			directions.reserve(arms.size());
			radii.reserve(arms.size());
			for(const auto& arm:arms) {
				const auto probe=ProbeSection(graph,*arm.section,arm.clearance,arm.from_start);
				directions.push_back(Normalized(probe.direction,context+" clearance direction"));
				radii.push_back(std::max(junction.diameter,probe.diameter)/2.0);
			}
			std::vector<double> next;
			next.reserve(arms.size());
			for(const auto& arm:arms) next.push_back(arm.base);
			for(std::size_t i=0;i<arms.size();++i) {
				for(std::size_t j=i+1;j<arms.size();++j) {
					next[i]=std::max(next[i],AcutePairwiseClearance(radii[i],radii[j],
						directions[i],directions[j],parameters.collision_safety_factor,context));
					next[j]=std::max(next[j],AcutePairwiseClearance(radii[j],radii[i],
						directions[j],directions[i],parameters.collision_safety_factor,context));
				}
			}
			const double child_cosine=ClampUnit(Dot(directions[first_arm],directions[second_arm]));
			const double half_sine=std::sqrt(std::max(0.0,(1.0-child_cosine)/2.0));
			if(!(half_sine>1.0e-12))
				throw std::runtime_error(context+": children have coincident clearance directions");
			const double common_child_clearance=parameters.collision_safety_factor
				*(radii[first_arm]+radii[second_arm])/(2.0*half_sine);
			next[first_arm]=std::max(next[first_arm],common_child_clearance);
			next[second_arm]=std::max(next[second_arm],common_child_clearance);

			bool changed=false;
			for(std::size_t i=0;i<arms.size();++i) {
				const double updated=std::max(arms[i].clearance,next[i]);
				if(updated-arms[i].clearance>1.0e-10*std::max(1.0,updated)) changed=true;
				arms[i].clearance=updated;
			}
			if(!changed) { converged=true; break; }
		}
		if(!converged)
			throw std::runtime_error(context+": pairwise clearance iteration did not converge");
		if(parent_arm>=0) result.upstream[branch]=arms[parent_arm].clearance;
		result.downstream[junction.children[0]]=arms[first_arm].clearance;
		result.downstream[junction.children[1]]=arms[second_arm].clearance;
	}
	return result;
}

} // namespace

SwcGraph SmoothSkeleton(const SwcGraph& input, const MeshParameters& parameters)
{
	parameters.Validate();
	SwcGraph work = input;
	const auto sections = work.Sections();
	std::vector<int> branches;
	for (std::size_t i=0; i<work.nodes.size(); ++i)
		if (work.is_branch(static_cast<int>(i))) branches.push_back(static_cast<int>(i));

	for (int iteration=0; iteration<parameters.noise_iterations; ++iteration) {
		for (int b : branches) {
			auto& node = work.nodes[b];
			const auto& parent = work.nodes.at(node.parent);
			const auto& child0 = work.nodes.at(node.children[0]);
			const auto& child1 = work.nodes.at(node.children[1]);
			const Vec3 average = (parent.position+child0.position+child1.position)/3.0;
			const double average_d = (parent.diameter+child0.diameter+child1.diameter)/3.0;
			node.position = node.position*(1.0-parameters.bifurcation_smoothing)+average*parameters.bifurcation_smoothing;
			node.diameter = node.diameter*(1.0-parameters.bifurcation_smoothing)+average_d*parameters.bifurcation_smoothing;
		}
		for (const auto& section : sections) {
			for (std::size_t j=1; j+1<section.size(); ++j) {
				auto& current = work.nodes[section[j]];
				const auto& previous = work.nodes[section[j-1]];
				const auto& next = work.nodes[section[j+1]];
				current.position += ((previous.position+next.position)/2.0-current.position)*parameters.noise_smoothing;
				current.diameter += ((previous.diameter+next.diameter)/2.0-current.diameter)*parameters.noise_smoothing;
			}
		}
	}

	std::vector<int> critical_map(work.nodes.size(), -1);
	SwcGraph output;
	for (std::size_t i=0; i<work.nodes.size(); ++i) {
		if (work.nodes[i].parent < 0 || work.nodes[i].children.size() != 1) {
			critical_map[i] = static_cast<int>(output.nodes.size());
			SwcNode node = work.nodes[i];
			node.type = 2;
			node.parent = -1;
			node.children.clear();
			node.spline_tangent={};
			output.nodes.push_back(node);
		}
	}
	const bool no_bifurcations = branches.empty();
	BranchSamplingOptions sampling;
	sampling.target_spacing = parameters.segment_length;
	const auto seam_partner=work.SeamPartners();
	sampling.max_spacing_over_diameter = parameters.max_spacing_over_diameter;
	sampling.max_turn_degrees = parameters.max_turn_degrees;
	sampling.max_diameter_change_fraction = parameters.max_diameter_change_fraction;
	sampling.upstream_clearance_over_diameter = parameters.upstream_clearance_over_diameter;
	sampling.downstream_clearance_over_diameter = parameters.downstream_clearance_over_diameter;
	const auto junction_clearance=ComputeJunctionClearances(work,sections,branches,parameters);
	for (const auto& section : sections) {
		std::vector<Vec3> points;
		std::vector<double> diameters;
		for (int index : section) {
			points.push_back(work.nodes[index].position);
			diameters.push_back(work.nodes[index].diameter);
		}
		int mode = 0;
		if (no_bifurcations) mode = 4;
		else if (work.is_branch(section.front()) && work.is_branch(section.back())) mode = 1;
		else if (work.is_terminal(section.back())) mode = 2;
		else if (work.is_root(section.front())) mode = 3;
		else throw std::runtime_error("cannot classify skeleton section");
		BranchClearance clearance;
		if(work.is_branch(section.front()))
			clearance.start=junction_clearance.downstream.at(section[1]);
		if(work.is_branch(section.back()))
			clearance.end=junction_clearance.upstream.at(section.back());
		// Ends of an opened loop are welded back together, not ports.
		sampling.synthetic_port_extensions=parameters.synthetic_port_extensions
			&& seam_partner[section.back()]<0;
		const auto samples = SampleBranch(points, diameters, sampling, clearance, mode,
			"section "+std::to_string(work.nodes[section.front()].id)
			+"->"+std::to_string(work.nodes[section.back()].id));
		int parent = critical_map.at(section.front());
		if (parent < 0) throw std::runtime_error("section start is not a critical node");
		if(!work.is_branch(section.front())) {
			output.nodes[parent].spline_tangent=Normalized(samples.front().tangent,"B-spline start tangent");
			output.nodes[parent].position=samples.front().point;
		}
		for (std::size_t j=1; j+1<samples.size(); ++j) {
			SwcNode node;
			node.type = 2;
			node.position = samples[j].point;
			node.diameter = samples[j].diameter;
			node.spline_tangent=Normalized(samples[j].tangent,"B-spline interior tangent");
			node.parent = parent;
			parent = static_cast<int>(output.nodes.size());
			output.nodes.push_back(node);
		}
		const int end = critical_map.at(section.back());
		if (end < 0) throw std::runtime_error("section end is not a critical node");
		if (output.nodes[end].parent >= 0)
			throw std::runtime_error("critical node received multiple parents");
		output.nodes[end].parent = parent;
		if(!work.is_branch(section.back())) {
			output.nodes[end].spline_tangent=Normalized(samples.back().tangent,"B-spline end tangent");
			output.nodes[end].position=samples.back().point;
		}
	}
	output.RebuildChildren();
	output.Validate();
	return output;
}

} // namespace tubular
