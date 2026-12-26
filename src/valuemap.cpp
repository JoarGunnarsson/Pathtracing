#include "valuemap.h"
#include "colors.h"

ValueMap::ValueMap(const int _data, const int _width, const int _height) {
    double* _data_ptr = new double[1]{(double) _data};
    initialise(_data_ptr, _width, _height);
}

ValueMap::ValueMap(const double _data, const int _width, const int _height) {
    double* _data_ptr = new double[1]{_data};
    initialise(_data_ptr, _width, _height);
}

ValueMap::ValueMap(const vec3& _data, const int _width, const int _height) {
    // TODO: I dont like using new here, maybe move to std::vector?
    double* _data_ptr = new double[3]{_data[0], _data[1], _data[2]};
    initialise(_data_ptr, _width, _height);
}

ValueMap::ValueMap(double* _data, const int _width, const int _height) {
    initialise(_data, _width, _height);
}

ValueMap::~ValueMap() {
    delete[] data;
}

void ValueMap::initialise(double* _data, const int _width, const int _height) {
    data = _data;
    width = _width;
    height = _height;
}

double ValueMap1D::get(const double u, const double v) const {
    if (std::isnan(u) || std::isnan(v)) {
        return 0;
    }
    size_t u_idx = static_cast<size_t>(static_cast<double>(width) * pos_fmod(u, 1.0));
    size_t v_idx = static_cast<size_t>(static_cast<double>(height) * pos_fmod(1 - v, 1.0));
    size_t index = (v_idx * static_cast<size_t>(width) + u_idx);
    return data[index];
}

double ValueMap1D::get_idx(const int u_idx, const int v_idx) const {
    size_t start_index = static_cast<size_t>(v_idx) * static_cast<size_t>(width) + static_cast<size_t>(u_idx);
    size_t max_size = static_cast<size_t>(width) * static_cast<size_t>(height);
    if (start_index > max_size) {
        throw std::runtime_error("Index out of range");
    }
    return data[start_index];
}

vec3 ValueMap3D::get(const double u, const double v) const {
    if (std::isnan(u) || std::isnan(v)) {
        return vec3(0, 0, 0);
    }
    size_t u_idx = static_cast<size_t>(static_cast<double>(width) * pos_fmod(u, 1.0));
    size_t v_idx = static_cast<size_t>(static_cast<double>(height) * pos_fmod(1 - v, 1.0));
    size_t start_index = 3 * (v_idx * static_cast<size_t>(width) + u_idx);
    return vec3(data[start_index], data[start_index + 1], data[start_index + 2]);
}

vec3 ValueMap3D::get_idx(const int u_idx, const int v_idx) const {
    size_t start_index = 3 * (static_cast<size_t>(v_idx) * static_cast<size_t>(width) + static_cast<size_t>(u_idx));
    size_t max_size = 3 * static_cast<size_t>(width) * static_cast<size_t>(height);

    if (u_idx > width) {
        throw std::runtime_error("u_idx cannot be larger than width!");
    }

    if (start_index + 2 > max_size) {
        throw std::runtime_error("Index out of range");
    }

    return vec3(data[start_index], data[start_index + 1], data[start_index + 2]);
}

template<typename ValueMapType>
ValueMapType* create_value_map(const std::string& file_name, const bool gamma_correct) {
    std::ifstream file(file_name, std::ios::binary);
    if (!file) {
        throw std::runtime_error("Could not open file '" + file_name + "'");
    }

    file.seekg(0, std::ios::end);
    std::streamsize size = file.tellg();
    file.seekg(0, std::ios::beg);

    size_t N = static_cast<size_t>(size) / sizeof(double);

    double* data = new double[N];
    if (!file.read(reinterpret_cast<char*>(data), size)) {
        throw std::runtime_error("Error reading file '" + file_name + "'");
    }

    if (data[0] < 0 || data[1] < 0 || data[2] < 0) {
        throw std::runtime_error("File '" + file_name + "' does not follow the expected format and cannot be loaded");
    }

    int width = static_cast<int>(data[0]);
    int height = static_cast<int>(data[1]);
    size_t dimension = static_cast<size_t>(data[2]);

    size_t num_values = static_cast<size_t>(width) * static_cast<size_t>(height) * dimension;
    if (num_values != N - 3) {
        throw std::runtime_error("File '" + file_name + "' does not follow the expected format and cannot be loaded");
    }
    double* data_array = new double[N - 3];
    for (size_t i = 3; i < N; ++i) {
        data_array[i - 3] = gamma_correct ? apply_gamma_correction(data[i]) : data[i];
    }

    delete[] data;
    return new ValueMapType(data_array, width, height);
}

ValueMap1D const* create_value_map_1D(const std::string& file_name) {
    // Gamma correction does not make any sense for ValueMap1Ds.
    return create_value_map<ValueMap1D>(file_name, false);
}

ValueMap3D const* create_value_map_3D(const std::string& file_name, const bool gamma_correct) {
    return create_value_map<ValueMap3D>(file_name, gamma_correct);
}
