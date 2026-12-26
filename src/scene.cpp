#include <nlohmann/json.hpp>
#include <fstream>
#include <string>
#include <unordered_map>

#include "scene.h"
#include "objects.h"
#include "objectunion.h"
#include "materials.h"
#include "camera.h"
#include "medium.h"
#include "valuemap.h"
#include "colors.h"

using json = nlohmann::json;

template<typename T>
void PointerManager::clear_pointer_array(T pointer_array) {
    for (size_t i = 0; i < pointer_array.size(); ++i) {
        delete pointer_array[i];
    }
}

PointerManager::~PointerManager() {
    clear_pointer_array(valuemaps);
    clear_pointer_array(media);
    clear_pointer_array(materials);
}

void PointerManager::add_valuemap(ValueMap const* const map) {
    valuemaps.push_back(map);
};

void PointerManager::add_medium(Medium const* const medium) {
    media.push_back(medium);
};

void PointerManager::add_material(Material const* const material) {
    materials.push_back(material);
};

void require_field(const json& data, const std::string& key) {
    if (!data.contains(key)) {
        throw std::runtime_error("JSON structure missing key '" + key + "'");
    }
}

template<typename T>
bool key_in_map(const T& map, const std::string& key) {
    return map.find(key) != map.end();
}

template<typename T>
void require_unique_key(const T& map, const std::string& key, const std::string& key_type) {
    if (key_in_map(map, key)) {
        throw std::runtime_error("Duplicate " + key_type + " entry '" + key + "' found");
    }
}

template<typename T>
void require_key_exists(const T& map, const std::string& key, const std::string& key_type) {
    if (!key_in_map(map, key)) {
        throw std::runtime_error(key_type + " entry '" + key + "' does not exist");
    }
}

vec3 get_vec3_param(const json& data, const std::string& key) {
    json vector_data = data[key];
    if (vector_data.size() != 3) {
        throw std::runtime_error("Data array'" + vector_data.dump() + "' should contain 3 elements, but contains " +
                                 std::to_string(vector_data.size()));
    }
    return vec3(vector_data[0], vector_data[1], vector_data[2]);
}

template<typename T>
void load_one_setting(const json& data, const std::string& key, T& setting) {
    if (data.contains(key)) {
        setting = data[key];
    }
}

void load_settings(const std::string& file_path) {
    std::ifstream settings_file(file_path);
    if (!settings_file.is_open()) {
        throw std::runtime_error("Could not open file '" + file_path + "'");
    }
    json data = json::parse(settings_file);

    load_one_setting(data, "WIDTH", constants::WIDTH);
    load_one_setting(data, "HEIGHT", constants::HEIGHT);
    load_one_setting(data, "samples_per_pixel", constants::samples_per_pixel);
    load_one_setting(data, "samples_per_iteration", constants::samples_per_iteration);
    if (constants::samples_per_iteration <= 0) {
        throw std::runtime_error("Setting 'samples_per_iteration' must be a positive number!");
    }

    load_one_setting(data, "max_recursion_depth", constants::max_recursion_depth);
    load_one_setting(data, "min_recursion_steps", constants::min_recursion_steps);
    load_one_setting(data, "number_of_threads", constants::number_of_threads);
    if (constants::number_of_threads <= 0) {
        throw std::runtime_error("'number_of_threads' must be 1 or greater.");
    }
    if (constants::number_of_threads > constants::max_number_of_threads) {
        std::clog << "Warning: The requested number of threads was greater than the maximum concurrency available. "
                     "Capping at "
                  << constants::max_number_of_threads << ".\n";
    }
    constants::number_of_threads = std::min<size_t>(constants::number_of_threads, constants::max_number_of_threads);

    load_one_setting(data, "use_gamma_correction", constants::use_gamma_correction);
    load_one_setting(data, "bvh_leaf_size", constants::bvh_leaf_size);
    if (constants::bvh_leaf_size < 1) {
        throw std::runtime_error("'bvh_leaf_size' must be 1 or greater.");
    }

    load_one_setting(data, "bvh_n_axis_splits", constants::bvh_n_axis_splits);
    if (constants::bvh_n_axis_splits < 1) {
        throw std::runtime_error("'bvh_n_axis_splits' must be 1 or greater.");
    }

    load_one_setting(data, "thin_film_iterations", constants::thin_film_iterations);
    if (constants::thin_film_iterations < 0) {
        throw std::runtime_error("'thin_film_iterations' must be 0 or greater.");
    }

    load_one_setting(data, "enable_next_event_estimation", constants::enable_next_event_estimation);
    load_one_setting(data, "enable_anti_aliasing", constants::enable_anti_aliasing);
}

std::vector<DenoisingTask> load_denoising_settings(const std::string& file_path) {
    std::vector<DenoisingTask> denoising_pipeline;

    std::ifstream denoising_settings_file(file_path);
    if (!denoising_settings_file.is_open()) {
        throw std::runtime_error("Could not open file '" + file_path + "'");
    }
    json data = json::parse(denoising_settings_file);

    require_field(data, "pipeline");
    for (json& element : data["pipeline"]) {
        DenoisingTask task;

        require_field(element, "mode");
        require_field(element, "parameters");
        task.mode = element["mode"];
        json parameters = element["parameters"];
        if (task.mode == "skip") {
            continue;
        }

        if (task.mode == "atrous") {
            AtrousParamters params;
            require_field(parameters, "iterations");
            require_field(parameters, "sigma_rt");
            require_field(parameters, "sigma_x");
            require_field(parameters, "sigma_n");
            params.iterations = parameters["iterations"];
            params.sigma_rt = parameters["sigma_rt"];
            params.sigma_x = parameters["sigma_x"];
            params.sigma_n = parameters["sigma_n"];

            if (std::pow(2, params.iterations) >= static_cast<double>(std::min(constants::WIDTH, constants::HEIGHT))) {
                throw std::runtime_error("Too many denoising iterations for this image size.");
            }
            task.params = params;
        }
        else if (task.mode == "median") {
            MedianFilterParamters params;
            require_field(parameters, "kernel_size");
            require_field(parameters, "threshold");
            params.kernel_size = parameters["kernel_size"];
            params.threshold = parameters["threshold"];

            if (static_cast<size_t>(params.kernel_size) > std::min<size_t>(constants::WIDTH, constants::HEIGHT)) {
                throw std::runtime_error("Median filter kernel size is too large for this image size.");
            }
            if (params.threshold < 0) {
                throw std::runtime_error("Median filter threshold cannot be negative.");
            }
            task.params = params;
        }
        else {
            throw std::runtime_error("'" + task.mode + "' is not a valid denoising mode.");
        }
        denoising_pipeline.push_back(task);
    }
    return denoising_pipeline;
}

vec3 get_rotation_parameters(const json& data) {
    require_field(data, "X");
    require_field(data, "Y");
    require_field(data, "Z");

    double X = data["X"];
    double Y = data["Y"];
    double Z = data["Z"];
    return vec3(Y, Z, X);
}

ValueMap1D const* load_valuemap1d(const json& data) {
    require_field(data, "parameters");
    json parameters = data["parameters"];

    if (parameters.contains("data")) {
        json map_data = parameters["data"];
        if (map_data.size() != 1) {
            throw std::runtime_error("Data array " + map_data.dump() + " should contain 1 element, but contains " +
                                     std::to_string(map_data.size()));
        }
        double value = map_data[0];
        return new ValueMap1D(value);
    }
    else if (parameters.contains("file")) {
        return create_value_map_1D(parameters["file"]);
    }
    else {
        throw std::runtime_error("ValueMap must contain either 'data' or 'file'");
    }
}

ValueMap3D const* load_valuemap3d(const json& data, const bool gamma_correct) {
    require_field(data, "parameters");
    json parameters = data["parameters"];

    if (parameters.contains("data")) {
        vec3 colour_data = get_vec3_param(parameters, "data");
        if (gamma_correct) {
            colour_data = apply_gamma_correction(colour_data);
        }
        return new ValueMap3D(colour_data);
    }
    else if (parameters.contains("file")) {
        return create_value_map_3D(parameters["file"], constants::use_gamma_correction);
    }
    else {
        throw std::runtime_error("ValueMap must contain either 'data' or 'file'");
    }
}

Medium const* load_medium(const json& data) {
    require_field(data, "parameters");
    json parameters = data["parameters"];

    require_field(parameters, "scattering_albedo");
    require_field(parameters, "absorption_albedo");
    require_field(parameters, "emission_coefficient");
    require_field(parameters, "refractive_index");

    vec3 scattering_albedo = get_vec3_param(parameters, "scattering_albedo");
    vec3 absorption_albedo = get_vec3_param(parameters, "absorption_albedo");
    vec3 emission_coefficient = get_vec3_param(parameters, "emission_coefficient");
    double refractive_index = parameters["refractive_index"];

    require_field(data, "subtype");
    std::string medium_type = data["subtype"];
    if (medium_type == "BeersLawMedium") {
        return new BeersLawMedium(scattering_albedo, absorption_albedo, emission_coefficient, refractive_index);
    }
    else if (medium_type == "HomogenousScatteringMedium") {
        return new HomogenousScatteringMedium(scattering_albedo, absorption_albedo, emission_coefficient,
                                              refractive_index);
    }
    else {
        throw std::runtime_error(medium_type + " is not a valid medium type");
    }
}

ThinFilmData* parse_film_data(const json& data, const SceneStore& store) {
    require_field(data, "thickness_map");
    require_field(data, "film_refractive_index");
    // TODO: This should not be a pointer... Also it is not being cleaned up
    ThinFilmData* film_data = new ThinFilmData;
    film_data->thickness_map = store.valuemap1d_store.find(data["thickness_map"])->second;
    film_data->film_refractive_index = static_cast<double>(data["film_refractive_index"]);
    return film_data;
}

Material const* load_material(const json& data, const SceneStore& store) {
    MaterialData material_data;

    require_field(data, "parameters");
    json parameters = data["parameters"];

    if (parameters.contains("albedo_map")) {
        std::string albedo_map = parameters["albedo_map"];
        require_key_exists(store.valuemap3d_store, albedo_map, "ValueMap3D");
        material_data.albedo_map = store.valuemap3d_store.find(albedo_map)->second;
    }
    if (parameters.contains("surface_refractive_index")) {
        material_data.surface_refractive_index = static_cast<double>(parameters["surface_refractive_index"]);
    }
    if (parameters.contains("film_refractive_index")) {
        material_data.film_refractive_index = static_cast<double>(parameters["film_refractive_index"]);
    }
    if (parameters.contains("extinction_coefficient")) {
        material_data.extinction_coefficient = static_cast<double>(parameters["extinction_coefficient"]);
    }
    if (parameters.contains("emission_color_map")) {
        std::string emission_color_map = parameters["emission_color_map"];
        require_key_exists(store.valuemap3d_store, emission_color_map, "ValueMap3D");
        material_data.emission_color_map = store.valuemap3d_store.find(emission_color_map)->second;
    }
    if (parameters.contains("light_intensity_map")) {
        std::string light_intensity_map = parameters["light_intensity_map"];
        require_key_exists(store.valuemap1d_store, light_intensity_map, "ValueMap1D");
        material_data.light_intensity_map = store.valuemap1d_store.find(light_intensity_map)->second;
    }
    if (parameters.contains("is_dielectric")) {
        material_data.is_dielectric = static_cast<bool>(parameters["is_dielectric"]);
    }
    if (parameters.contains("thin_film")) {
        material_data.thin_film_data = parse_film_data(parameters["thin_film"], store);
    }
    if (parameters.contains("roughness_map")) {
        std::string roughness_map = parameters["roughness_map"];
        require_key_exists(store.valuemap1d_store, roughness_map, "ValueMap1D");
        material_data.roughness_map = store.valuemap1d_store.find(roughness_map)->second;
    }
    if (parameters.contains("is_light_source")) {
        material_data.is_light_source = static_cast<bool>(parameters["is_light_source"]);
    }
    if (parameters.contains("internal_medium")) {
        std::string internal_medium = parameters["internal_medium"];
        require_key_exists(store.medium_store, internal_medium, "internal_medium");
        material_data.internal_medium = store.medium_store.find(internal_medium)->second;
    }
    if (parameters.contains("external_medium")) {
        std::string external_medium = parameters["external_medium"];
        require_key_exists(store.medium_store, external_medium, "external_medium");
        material_data.external_medium = store.medium_store.find(external_medium)->second;
    }
    if (parameters.contains("transparency_map")) {
        std::string transparency_map = parameters["transparency_map"];
        require_key_exists(store.valuemap1d_store, transparency_map, "ValueMap1D");
        material_data.transparency_map = store.valuemap1d_store.find(transparency_map)->second;
    }

    require_field(data, "subtype");
    std::string material_type = data["subtype"];
    if (material_type == "Diffuse") {
        return new DiffuseMaterial(material_data);
    }
    else if (material_type == "Reflective") {
        return new ReflectiveMaterial(material_data);
    }
    else if (material_type == "Transparent") {
        return new TransparentMaterial(material_data);
    }
    else if (material_type == "Glossy") {
        return new GlossyMaterial(material_data);
    }
    else if (material_type == "MetallicMicrofacet") {
        return new MetallicMicrofacetMaterial(material_data);
    }
    else if (material_type == "ReflectiveMicrofacet") {
        return new ReflectiveMicrofacetMaterial(material_data);
    }
    else if (material_type == "TransparentMicrofacet") {
        return new TransparentMicrofacetMaterial(material_data);
    }
    else {
        throw std::runtime_error(material_type + " is not a valid material type");
    }
}

Object const* load_object(const json& data, const SceneStore& store) {
    require_field(data, "subtype");
    std::string object_type = data["subtype"];

    require_field(data, "parameters");
    json parameters = data["parameters"];

    require_field(parameters, "material");
    require_key_exists(store.material_store, parameters["material"], "Material");
    Material const* material = store.material_store.find(parameters["material"])->second;

    if (object_type == "Sphere") {
        require_field(parameters, "position");
        require_field(parameters, "radius");

        vec3 position = get_vec3_param(parameters, "position");
        double radius = parameters["radius"];
        return new Sphere(position, radius, material);
    }
    else if (object_type == "Plane") {
        require_field(parameters, "position");
        require_field(parameters, "v1");
        require_field(parameters, "v2");

        vec3 position = get_vec3_param(parameters, "position");
        vec3 v1 = get_vec3_param(parameters, "v1");
        vec3 v2 = get_vec3_param(parameters, "v2");
        return new Plane(position, v1, v2, material);
    }
    else if (object_type == "Rectangle") {
        require_field(parameters, "position");
        require_field(parameters, "v1");
        require_field(parameters, "v2");
        require_field(parameters, "L1");
        require_field(parameters, "L2");

        vec3 position = get_vec3_param(parameters, "position");
        vec3 v1 = get_vec3_param(parameters, "v1");
        vec3 v2 = get_vec3_param(parameters, "v2");
        double L1 = parameters["L1"];
        double L2 = parameters["L2"];
        return new Rectangle(position, v1, v2, L1, L2, material);
    }
    else if (object_type == "Triangle") {
        require_field(parameters, "p1");
        require_field(parameters, "p2");
        require_field(parameters, "p3");

        vec3 p1 = get_vec3_param(parameters, "p1");
        vec3 p2 = get_vec3_param(parameters, "p2");
        vec3 p3 = get_vec3_param(parameters, "p3");
        return new Triangle(p1, p2, p3, material);
    }
    else if (object_type == "ObjectUnion") {
        require_field(parameters, "file");

        std::string file_name = parameters["file"];
        bool enable_smooth_shading = parameters.contains("enable_smooth_shading") ?
                                         static_cast<bool>(parameters["enable_smooth_shading"]) :
                                         false;

        bool move_object = parameters.contains("center") ? true : false;
        bool scale_object = parameters.contains("size") ? true : false;
        bool rotate_object = parameters.contains("orientation") ? true : false;

        vec3 center = parameters.contains("center") ? get_vec3_param(parameters, "center") : vec3(0);
        double size = parameters.contains("size") ? static_cast<double>(parameters["size"]) : 0;
        vec3 orientation =
            parameters.contains("orientation") ? get_rotation_parameters(parameters["orientation"]) : vec3(0);

        ObjectTransform transform{move_object, rotate_object, scale_object, center, orientation, size};
        return load_object_model(file_name, material, enable_smooth_shading, transform);
    }
    else {
        throw std::runtime_error(object_type + " is not a valid object type");
    }
}

Camera load_camera(const json& data) {
    require_field(data, "camera");
    json camera_data = data["camera"];

    require_field(camera_data, "camera_position");
    vec3 camera_position = get_vec3_param(camera_data, "camera_position");

    require_field(camera_data, "orientation");
    vec3 YZX = get_rotation_parameters(camera_data["orientation"]);

    require_field(camera_data, "camera_width");
    double camera_width = camera_data["camera_width"];

    require_field(camera_data, "focal_length");
    double focal_length = camera_data["focal_length"];

    std::string depth_of_field_mode = "none";
    double focus_distance = 0;
    double aperture_size = 0;
    if (camera_data.contains("depth_of_field_mode")) {
        depth_of_field_mode = camera_data["depth_of_field_mode"];

        require_field(camera_data, "focus_distance");
        require_field(camera_data, "aperture_size");

        focus_distance = camera_data["focus_distance"];
        aperture_size = camera_data["aperture_size"];
    }

    double X = YZX[2];
    double Y = YZX[0];
    double Z = YZX[1];
    return Camera(camera_position, X, Y, Z, camera_width, focal_length, depth_of_field_mode, aperture_size,
                  focus_distance);
}

void populate_scene_store(json& scene_data, SceneStore& store, PointerManager* manager) {
    require_field(scene_data, "valuemaps");
    for (json& element : scene_data["valuemaps"]) {
        require_field(element, "name");
        std::string name = element["name"];

        require_field(element, "type");
        std::string type = element["type"];

        if (type == "ValueMap1D") {
            require_unique_key(store.valuemap1d_store, name, "valuemap");
            ValueMap1D const* map = load_valuemap1d(element);
            store.valuemap1d_store[name] = map;
            manager->add_valuemap(map);
        }
        else if (type == "ValueMap3D") {
            // We assume ValueMap3D is only used for color data.
            // In the future it might also be used for normal maps etc.
            // But in that case, special handling of each type would probably
            // be required anyway.
            require_unique_key(store.valuemap3d_store, name, "valuemap");
            ValueMap3D const* map = load_valuemap3d(element, constants::use_gamma_correction);
            store.valuemap3d_store[name] = map;
            manager->add_valuemap(map);
        }
        else {
            throw std::runtime_error("Found invalid type in ValueMap array: " + type);
        }
    }

    require_field(scene_data, "media");
    for (json& element : scene_data["media"]) {
        require_field(element, "name");
        std::string name = element["name"];

        require_field(element, "type");
        std::string type = element["type"];

        if (type == "Medium") {
            require_unique_key(store.medium_store, name, "medium");
            Medium const* medium = load_medium(element);
            store.medium_store[name] = medium;
            manager->add_medium(medium);
        }
        else {
            throw std::runtime_error("Found invalid type in medium array: " + type);
        }
    }

    for (json& element : scene_data["materials"]) {
        require_field(element, "name");
        std::string name = element["name"];

        require_field(element, "type");
        std::string type = element["type"];

        if (type == "Material") {
            require_unique_key(store.material_store, name, "material");
            Material const* material = load_material(element, store);
            store.material_store[name] = material;
            manager->add_material(material);
        }
        else {
            throw std::runtime_error("Found invalid type in material array: " + type);
        }
    }

    for (json& element : scene_data["objects"]) {
        require_field(element, "name");
        std::string name = element["name"];

        require_field(element, "type");
        std::string type = element["type"];

        if (type == "Object") {
            require_unique_key(store.object_store, name, "object");
            Object const* object = load_object(element, store);
            store.object_store[name] = object;
        }
        else {
            throw std::runtime_error("Found invalid type in object array: " + type);
        }
    }
}

Scene load_scene(const std::string& file_path) {
    std::ifstream scene_file(file_path);
    if (!scene_file.is_open()) {
        throw std::runtime_error("Could not open file '" + file_path + "'");
    }
    json scene_data = json::parse(scene_file);

    PointerManager* manager = new PointerManager();
    SceneStore store;
    populate_scene_store(scene_data, store, manager);

    size_t number_of_objects = store.object_store.size();
    Object const** objects = new Object const*[number_of_objects];
    int i = 0;
    for (auto& [key, value] : store.object_store) {
        objects[i] = value;
        i++;
    }

    require_field(scene_data, "background_medium");
    require_key_exists(store.medium_store, scene_data["background_medium"], "Medium");
    Medium const* background_medium = store.medium_store.find(scene_data["background_medium"])->second;

    Camera camera = load_camera(scene_data);

    vec3 background_color = vec3(0.0);
    if (scene_data.contains("background_color")) {
        background_color = get_vec3_param(scene_data, "background_color");
    }

    Scene scene;
    scene.objects = objects;
    scene.camera = camera;
    scene.number_of_objects = static_cast<int>(number_of_objects);
    scene.pointer_manager = manager;
    scene.medium = background_medium;
    scene.background_color = background_color;
    return scene;
}
