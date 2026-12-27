#include "materials.h"

// Precomputed data (see python_utils/thin_film.py)
const ValueMap3D* irradiance_map = create_value_map_3D("./maps/irr.dat", false);

void transparent_fresnel_irradiance(vec3& result, bool& is_reflected, const vec3& F_r) {
    double random_num = random_uniform(0, 1);
    if (F_r[0] == F_r[1] && F_r[1] == F_r[2]) {
        is_reflected = random_num <= F_r[0];
        result = colors::WHITE;
    }
    else {
        int channel = random_int(0, 2);
        is_reflected = random_num <= F_r[channel];
        double reflection_probability = (F_r[0] + F_r[1] + F_r[2]) / 3.0;
        result = is_reflected ? F_r / reflection_probability : (vec3(1) - F_r) / (1 - reflection_probability);
    }
}

BrdfData sample_transparent_ray(const Hit& hit, const double, const double) {
    BrdfData data;
    data.type = ReflectionType::TRANSMITTED;
    data.outgoing_vector = hit.incident_vector;
    data.brdf_over_pdf = colors::WHITE;
    data.pdf = 0; // Cannot sample a dirac distribution, so we set it to 0.
    return data;
}

Material::Material(MaterialData data) {
    if (!data.albedo_map) {
        data.albedo_map = new ValueMap3D(colors::BLACK);
    }

    if (!data.emission_color_map) {
        data.emission_color_map = new ValueMap3D(colors::BLACK);
    }

    if (!data.light_intensity_map) {
        data.light_intensity_map = new ValueMap1D(0);
    }

    if (!data.roughness_map) {
        data.roughness_map = new ValueMap1D(0);
    }

    if (!data.transparency_map) {
        data.transparency_map = new ValueMap1D(0);
    }

    albedo_map = data.albedo_map;
    surface_refractive_index = data.surface_refractive_index;
    emission_color_map = data.emission_color_map;
    light_intensity_map = data.light_intensity_map;
    is_light_source = data.is_light_source;

    is_dielectric = data.is_dielectric;
    if (is_dielectric) {
        extinction_coefficient = 0;
    }
    else {
        extinction_coefficient = data.extinction_coefficient;
    }

    has_thin_film = data.has_thin_film;
    if (data.has_thin_film) {
        thin_film_data = data.thin_film_data;
    }

    roughness_map = data.roughness_map;

    internal_medium = data.internal_medium;
    external_medium = data.external_medium;

    transparency_map = data.transparency_map;
}

// TODO: This is a bad name.
bool Material::allow_direct_light(const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return true;
    }
    return false;
}

void Material::get_refractive_indices(const bool, double& n1, double& k1, double& n2, double& k2) const {
    n1 = 0, k1 = 0, n2 = 0, k2 = 0;
}

vec3 Material::eval(const Hit&, const vec3&, const double, const double) const {
    return vec3(0);
}

BrdfData Material::sample(const Hit&, const double, const double) const {
    return BrdfData();
}
double Material::brdf_pdf(const vec3&, const vec3&, const vec3&, const double, const double) const {
    return 0;
}

vec3 Material::get_light_emittance(const double u, const double v) const {
    return emission_color_map->get(u, v) * light_intensity_map->get(u, v);
}

bool Material::sample_transparency_map(const double u, const double v) const {
    // Samples the transparency map, returning 'true' if the material should be interpreted as transparent.
    double transparency = transparency_map->get(u, v);
    double rand = random_uniform(0, 1);
    return rand <= transparency;
}

double fresnel_R(const double cos_incident, const double n1, const double n2) {
    return fresnel_dielectric(cos_incident, n1, n2);
}

double fresnel_T(const double cos_incident, const double n1, const double n2) {
    return 1 - fresnel_R(cos_incident, n1, n2);
}

double c_coeff(const int m, const double cos_incident, const double cos_2, const double n1, const double n2,
               const double n3) {
    double T_12 = fresnel_T(cos_incident, n1, n2);
    double T_21 = fresnel_T(cos_2, n2, n1);
    double R_23 = fresnel_R(cos_2, n2, n3);
    double R_21 = fresnel_R(cos_2, n2, n1);
    double R_star = (T_12 * T_21 * R_23) / (1 - R_23 * R_21);

    if (m == 0) {
        double R_12 = fresnel_R(cos_incident, n1, n2);
        return R_12 + R_star;
    }

    return std::pow(std::sqrt(R_23 * R_21), m) * (R_star - std::max(0.0, std::sqrt(T_12 * T_21)));
}

inline vec3 Material::evaluate_sensitivity(vec3 OPD, vec3 shift) const {
    vec3 mD = 2 * M_PI * OPD;
    vec3 metadata = irradiance_map->get_idx(0, 0);
    double maximum_wavelength = metadata[0];
    double n_samples = metadata[1];

    int idx = static_cast<int>(std::floor(mD[0] * 1e-9 / maximum_wavelength * (n_samples - 1)));
    if (idx >= n_samples) {
        return vec3(0);
    }

    vec3 real = irradiance_map->get_idx(idx + 1, 0);
    vec3 imaginary = irradiance_map->get_idx(idx + 1, 1);

    vec3 xyz;

    for (int i = 0; i < 3; i++) {
        xyz[i] = std::cos(shift[i]) * real[i] + std::sin(shift[i]) * imaginary[i];
    }

    return xyz;
}

vec3 Material::Reflectance(const double cos_incident, const double n1, const double k1, const double n2,
                           const double k2, const double u, const double v) const {
    if (!this->has_thin_film) {
        return vec3(fresnel_multiplier(cos_incident, n1, k1, n2, k2, is_dielectric));
    }

    // TODO: Does this need to be changed for conductors?
    // The summation starts with the first inter-reflection, so we use phi_21 not phi_12.
    double phi_21 = 0.0, phi_23 = 0.0;
    if (thin_film_data.film_refractive_index < 1) {
        phi_21 = M_PI;
    }

    if (thin_film_data.film_refractive_index < n2) {
        phi_23 = M_PI;
    }

    double phi_2 = phi_21 + phi_23;
    double thickness_nm = thin_film_data.thickness_map->get(u, v);

    double film_refractive_index = thin_film_data.film_refractive_index;
    double cos_transmitted_squared = 1 - pow(n1, 2) / pow(film_refractive_index, 2) * (1 - pow(cos_incident, 2));
    if (cos_transmitted_squared < 0) {
        return vec3(1);
    }

    double cos_transmitted = std::sqrt(cos_transmitted_squared);
    double c_0 = c_coeff(0, cos_incident, cos_transmitted, n1, film_refractive_index, n2);
    double optical_distance = 2 * film_refractive_index * thickness_nm * cos_transmitted;
    vec3 reflectance = vec3(c_0);
    for (int m = 1; m <= constants::thin_film_iterations; m++) {
        double mD = m * optical_distance;
        double c_m = c_coeff(m, cos_incident, cos_transmitted, n1, film_refractive_index, n2);
        reflectance += 2.0 * c_m * evaluate_sensitivity(vec3(mD), vec3(m * phi_2));
    }

    const double r = 2.3646381 * reflectance[0] - 0.8965361 * reflectance[1] - 0.4680737 * reflectance[2];
    const double g = -0.5151664 * reflectance[0] + 1.4264000 * reflectance[1] + 0.0887608 * reflectance[2];
    const double b = 0.0052037 * reflectance[0] - 0.0144081 * reflectance[1] + 1.0092106 * reflectance[2];
    reflectance[0] = r;
    reflectance[1] = g;
    reflectance[2] = b;
    reflectance.clamp_negative();
    return reflectance;
}

vec3 DiffuseMaterial::eval(const Hit&, const vec3&, const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return colors::BLACK;
    }
    return albedo_map->get(u, v) / M_PI;
}

BrdfData DiffuseMaterial::sample(const Hit& hit, const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return sample_transparent_ray(hit, u, v);
    }
    vec3 outgoing_vector = sample_cosine_hemisphere(hit.normal_vector);
    BrdfData data;
    data.outgoing_vector = outgoing_vector;
    data.brdf_over_pdf = albedo_map->get(u, v);
    data.pdf = brdf_pdf(outgoing_vector, hit.incident_vector, hit.normal_vector, u, v);
    data.type = ReflectionType::DIFFUSE;
    return data;
}

double DiffuseMaterial::brdf_pdf(const vec3& outgoing_vector, const vec3&, const vec3& normal_vector, const double,
                                 const double) const {
    return std::max(dot_vectors(outgoing_vector, normal_vector), 0.0) / M_PI;
}

vec3 ReflectiveMaterial::eval(const Hit&, const vec3&, const double, const double) const {
    return colors::BLACK;
}

BrdfData ReflectiveMaterial::sample(const Hit& hit, const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return sample_transparent_ray(hit, u, v);
    }
    vec3 outgoing_vector = reflect_vector(hit.incident_vector, hit.normal_vector);
    BrdfData data;
    data.outgoing_vector = outgoing_vector;
    data.brdf_over_pdf = is_dielectric ? colors::WHITE : albedo_map->get(u, v);
    data.pdf = 0; // Cannot sample a dirac distribution, so we set it to 0.
    data.type = ReflectionType::REFLECTED;
    return data;
}

double ReflectiveMaterial::brdf_pdf(const vec3&, const vec3&, const vec3&, const double, const double) const {
    return 0;
}

bool TransparentMaterial::allow_direct_light(const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return true;
    }
    double n1 = internal_medium ? internal_medium->refractive_index : 1.0;
    double n2 = external_medium ? external_medium->refractive_index : 1.0;
    return n1 == n2;
}

void TransparentMaterial::get_refractive_indices(const bool outside, double& n1, double& k1, double& n2,
                                                 double& k2) const {
    k1 = 0, k2 = 0;
    if (outside) {
        n1 = this->external_medium ? this->external_medium->refractive_index : 1.0;
        n2 = this->internal_medium ? this->internal_medium->refractive_index : 1.0;
    }
    else {
        n1 = this->internal_medium ? this->internal_medium->refractive_index : 1.0;
        n2 = this->external_medium ? this->external_medium->refractive_index : 1.0;
    }
}

vec3 TransparentMaterial::eval(const Hit&, const vec3&, const double, const double) const {
    return colors::BLACK;
}

BrdfData TransparentMaterial::sample(const Hit& hit, const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return sample_transparent_ray(hit, u, v);
    }
    double n1, k1, n2, k2;
    this->get_refractive_indices(hit.outside, n1, k1, n2, k2);

    vec3 transmitted_vector = refract_vector(hit.incident_vector, -hit.normal_vector, n1 / n2);

    vec3 F_r = vec3(1);
    if (transmitted_vector.length_squared() != 0) {
        double cos_incident = -dot_vectors(hit.incident_vector, hit.normal_vector);
        F_r = Reflectance(cos_incident, n1, 0, n2, 0, u, v);
    }

    bool is_reflected;
    vec3 brdf_colour;
    transparent_fresnel_irradiance(brdf_colour, is_reflected, F_r);

    BrdfData data;
    if (is_reflected) {
        data.type = ReflectionType::REFLECTED;
        data.outgoing_vector = reflect_vector(hit.incident_vector, hit.normal_vector);
    }
    else {
        data.type = ReflectionType::TRANSMITTED;
        data.outgoing_vector = transmitted_vector;
    }
    data.brdf_over_pdf = brdf_colour;
    data.pdf = 0; // Cannot sample a dirac distribution, so we set it to 0.
    return data;
}

double MicrofacetMaterial::chi(const double x) const {
    return x > 0 ? 1 : 0;
}

double MicrofacetMaterial::get_alpha(const double u, const double v) const {
    // roughness for 0.01 and above seems to work without nans - perhaps set that as the limit?
    return std::max(roughness_map->get(u, v), constants::EPSILON);
}

double MicrofacetMaterial::D(const vec3& half_vector, const vec3& normal_vector, const double alpha) const {
    double cos_theta = std::fmin(dot_vectors(half_vector, normal_vector), 1);
    double cos_theta_2 = cos_theta * cos_theta;
    double cos_theta_4 = cos_theta_2 * cos_theta_2;
    double tan_theta = sqrt((1.0 - cos_theta_2) / (cos_theta_2));
    double chi_factor = chi(cos_theta);
    double alpha_b_2 = alpha * alpha;
    double fraction = 1.0 / (M_PI * alpha_b_2 * cos_theta_4);
    double exp_factor = std::exp(-(tan_theta * tan_theta) / alpha_b_2);
    return chi_factor * fraction * exp_factor;
}

double MicrofacetMaterial::G1(const vec3& half_vector, const vec3& normal_vector, const vec3& v,
                              const double alpha) const {
    // Uses convention of v facing away from intersection.
    double cos_theta = dot_vectors(half_vector, v);
    double tan_theta = sqrt((1.0 - cos_theta * cos_theta) / (cos_theta * cos_theta));
    double a = 1.0 / (alpha * tan_theta);

    double approximation = a < 1.6 ? (3.535 * a + 2.181 * a * a) / (1.0 + 2.276 * a + 2.577 * a * a) : 1.0;

    return chi(cos_theta / dot_vectors(v, normal_vector)) * approximation;
}

double MicrofacetMaterial::G(const vec3& half_vector, const vec3& normal_vector, const vec3& incident_vector,
                             const vec3& outgoing_vector, const double alpha) const {
    return G1(half_vector, normal_vector, -incident_vector, alpha) *
           G1(half_vector, normal_vector, outgoing_vector, alpha);
}

vec3 MicrofacetMaterial::sample_half_vector(const vec3& normal_vector, const double alpha) const {
    // Samples half_angle_vector
    double r1 = random_uniform(0, 1);
    double r2 = random_uniform(0, 1);
    double phi = 2 * M_PI * r2;
    double tan_theta2 = -alpha * alpha * std::log(1 - r1);
    double cos_theta2 = 1.0 / (1.0 + tan_theta2);

    double cos_theta = sqrt(cos_theta2);
    double sin_theta = sqrt(1 - cos_theta2);

    vec3 x_hat;
    vec3 y_hat;
    set_perpendicular_vectors(normal_vector, x_hat, y_hat);
    return x_hat * sin_theta * cos(phi) + y_hat * sin_theta * sin(phi) + normal_vector * cos_theta;
}

double MicrofacetMaterial::diffuse_pdf(const vec3& outgoing_vector, const vec3& normal_vector) const {
    return std::max(dot_vectors(normal_vector, outgoing_vector) / M_PI, 0.0);
}

double MicrofacetMaterial::specular_pdf(const vec3& outgoing_vector, const vec3& incident_vector,
                                        const vec3& normal_vector, const double u, const double v) const {
    vec3 half_vector = normalize_vector(outgoing_vector - incident_vector);

    double half_vector_pdf = D(half_vector, normal_vector, get_alpha(u, v)) * dot_vectors(half_vector, normal_vector);
    return std::max(half_vector_pdf / (4.0 * dot_vectors(outgoing_vector, half_vector)), 0.0);
}

void GlossyMaterial::get_refractive_indices(const bool outside, double& n1, double& k1, double& n2, double& k2) const {
    k1 = 0, k2 = 0;
    if (outside) {
        n1 = this->external_medium ? this->external_medium->refractive_index : 1.0;
        n2 = surface_refractive_index;
    }
    else {
        n1 = this->internal_medium ? this->internal_medium->refractive_index : 1.0;
        n2 = surface_refractive_index;
    }
}

vec3 GlossyMaterial::eval(const Hit& hit, const vec3& outgoing_vector, const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return colors::BLACK;
    }

    vec3 half_vector = normalize_vector(outgoing_vector - hit.incident_vector);

    double n1, k1, n2, k2;
    this->get_refractive_indices(hit.outside, n1, k1, n2, k2);

    double i_dot_h = -dot_vectors(hit.incident_vector, half_vector);

    vec3 F_r = Reflectance(i_dot_h, n1, 0, n2, 0, u, v);

    double fac1 = std::min((1.0 - dot_vectors(hit.normal_vector, -hit.incident_vector) / 2.0), 1.0);
    double fac2 = std::min((1.0 - dot_vectors(hit.normal_vector, outgoing_vector) / 2.0), 1.0);
    vec3 diffuse = albedo_map->get(u, v) * 28.0 / (23.0 * M_PI) * (vec3(1.0) - F_r) *
                   (1 - fac1 * fac1 * fac1 * fac1 * fac1) * (1 - fac2 * fac2 * fac2 * fac2 * fac2);

    double alpha = get_alpha(u, v);
    vec3 reflection_color = is_dielectric ? colors::WHITE : albedo_map->get(u, v);
    double d_factor = D(half_vector, hit.normal_vector, alpha) * dot_vectors(half_vector, hit.normal_vector);
    double g_factor = G(half_vector, hit.normal_vector, hit.incident_vector, outgoing_vector, alpha);
    double denom_factor = -1.0 / (4.0 * dot_vectors(hit.incident_vector, hit.normal_vector) *
                                  dot_vectors(hit.normal_vector, outgoing_vector));
    vec3 specular = reflection_color * F_r * d_factor * g_factor * denom_factor;
    return diffuse + specular;
}

vec3 GlossyMaterial::sample_outgoing(const vec3& incident_vector, const vec3& normal_vector, const double u,
                                     const double v) const {
    double rand_1 = random_uniform(0, 1);
    if (rand_1 <= 0.5) {
        return sample_cosine_hemisphere(normal_vector);
    }
    else {
        vec3 half_vector = sample_half_vector(normal_vector, get_alpha(u, v));
        return reflect_vector(incident_vector, half_vector);
    }
}

BrdfData GlossyMaterial::sample(const Hit& hit, const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return sample_transparent_ray(hit, u, v);
    }
    BrdfData brdf_data;
    brdf_data.outgoing_vector = sample_outgoing(hit.incident_vector, hit.normal_vector, u, v);
    brdf_data.pdf = brdf_pdf(brdf_data.outgoing_vector, hit.incident_vector, hit.normal_vector, u, v);
    brdf_data.brdf_over_pdf = brdf_data.pdf == 0 ?
                                  0 :
                                  eval(hit, brdf_data.outgoing_vector, u, v) *
                                      dot_vectors(brdf_data.outgoing_vector, hit.normal_vector) / brdf_data.pdf;
    brdf_data.type = ReflectionType::DIFFUSE;
    // TODO: The above cos term, should it be normal vector or half vector? I think maybe it was half vector before but I changed it? But test anyways.
    return brdf_data;
}

double GlossyMaterial::brdf_pdf(const vec3& outgoing_vector, const vec3& incident_vector, const vec3& normal_vector,
                                const double u, const double v) const {
    return 0.5 * (diffuse_pdf(outgoing_vector, normal_vector) +
                  specular_pdf(outgoing_vector, incident_vector, normal_vector, u, v));
}

static MaterialData ensure_metallic(MaterialData data) {
    data.is_dielectric = false;
    return data;
}

MetallicMicrofacetMaterial::MetallicMicrofacetMaterial(MaterialData data) : MicrofacetMaterial(ensure_metallic(data)) {}

void MetallicMicrofacetMaterial::get_refractive_indices(const bool outside, double& n1, double& k1, double& n2,
                                                        double& k2) const {
    // All transparent materials have to be dielectric.
    if (outside) {
        n1 = external_medium ? external_medium->refractive_index : 1.0;
        k1 = 0;
        n2 = surface_refractive_index;
        k2 = extinction_coefficient;
    }
    else {
        n1 = surface_refractive_index;
        k1 = extinction_coefficient;
        n2 = external_medium ? external_medium->refractive_index : 1.0;
        k2 = 0;
    }
}

vec3 MetallicMicrofacetMaterial::eval(const Hit& hit, const vec3& outgoing_vector, const double u,
                                      const double v) const {
    // compute fresnel glossy is kind of redundan. New method that returns refractive indices etc.
    vec3 half_vector = normalize_vector(outgoing_vector - hit.incident_vector);

    double n1, k1, n2, k2;
    this->get_refractive_indices(hit.outside, n1, k1, n2, k2);

    double i_dot_h = -dot_vectors(hit.incident_vector, half_vector);

    vec3 F_r = Reflectance(i_dot_h, n1, k1, n2, k2, u, v);

    double alpha = get_alpha(u, v);
    vec3 reflection_color = albedo_map->get(u, v);
    double d_factor = D(half_vector, hit.normal_vector, alpha) * dot_vectors(half_vector, hit.normal_vector);
    double g_factor = G(half_vector, hit.normal_vector, hit.incident_vector, outgoing_vector, alpha);
    double denom_factor = -1.0 / (4.0 * dot_vectors(hit.incident_vector, hit.normal_vector) *
                                  dot_vectors(hit.normal_vector, outgoing_vector));
    vec3 specular = reflection_color * F_r * d_factor * g_factor * denom_factor;
    return specular;
}

vec3 MetallicMicrofacetMaterial::sample_outgoing(const vec3& incident_vector, const vec3& normal_vector, const double u,
                                                 const double v) const {
    vec3 half_vector = sample_half_vector(normal_vector, get_alpha(u, v));
    return reflect_vector(incident_vector, half_vector);
}

BrdfData MetallicMicrofacetMaterial::sample(const Hit& hit, const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return sample_transparent_ray(hit, u, v);
    }
    BrdfData brdf_data;
    brdf_data.outgoing_vector = sample_outgoing(hit.incident_vector, hit.normal_vector, u, v);
    brdf_data.pdf = brdf_pdf(brdf_data.outgoing_vector, hit.incident_vector, hit.normal_vector, u, v);
    brdf_data.brdf_over_pdf = brdf_data.pdf == 0 ?
                                  0 :
                                  eval(hit, brdf_data.outgoing_vector, u, v) *
                                      dot_vectors(brdf_data.outgoing_vector, hit.normal_vector) / brdf_data.pdf;
    brdf_data.type = ReflectionType::DIFFUSE;
    // TODO: The above cos term, should it be normal vector or half vector? I think maybe it was half vector before but I changed it? But test anyways.
    return brdf_data;
}

double MetallicMicrofacetMaterial::brdf_pdf(const vec3& outgoing_vector, const vec3& incident_vector,
                                            const vec3& normal_vector, const double u, const double v) const {
    return specular_pdf(outgoing_vector, incident_vector, normal_vector, u, v);
}

vec3 ReflectiveMicrofacetMaterial::eval(const Hit& hit, const vec3& outgoing_vector, const double u,
                                        const double v) const {
    if (sample_transparency_map(u, v)) {
        return colors::BLACK;
    }
    vec3 half_vector = normalize_vector(outgoing_vector - hit.incident_vector);

    double alpha = get_alpha(u, v);
    double d_factor = D(half_vector, hit.normal_vector, alpha) * dot_vectors(half_vector, hit.normal_vector);
    double g_factor = G(half_vector, hit.normal_vector, hit.incident_vector, outgoing_vector, alpha);
    double denom_factor = -1.0 / (4.0 * dot_vectors(hit.incident_vector, hit.normal_vector) *
                                  dot_vectors(hit.normal_vector, outgoing_vector));
    vec3 specular = albedo_map->get(u, v) * d_factor * g_factor * denom_factor;
    return specular;
}

bool TransparentMicrofacetMaterial::allow_direct_light(const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return true;
    }

    if (this->get_alpha(u, v) > constants::EPSILON) {
        return false;
    }

    double n1 = internal_medium ? internal_medium->refractive_index : 1.0;
    double n2 = external_medium ? external_medium->refractive_index : 1.0;
    return n1 == n2;
}

void TransparentMicrofacetMaterial::get_refractive_indices(const bool outside, double& n1, double& k1, double& n2,
                                                           double& k2) const {
    k1 = 0, k2 = 0;
    if (outside) {
        n1 = this->external_medium ? this->external_medium->refractive_index : 1.0;
        n2 = this->internal_medium ? this->internal_medium->refractive_index : 1.0;
    }
    else {
        n1 = this->internal_medium ? this->internal_medium->refractive_index : 1.0;
        n2 = this->external_medium ? this->external_medium->refractive_index : 1.0;
    }
}

vec3 TransparentMicrofacetMaterial::eval(const Hit&, const vec3&, const double, const double) const {
    return vec3(0.0);
};

vec3 TransparentMicrofacetMaterial::sample_outgoing(vec3& half_vector, vec3& weighting, const vec3& incident_vector,
                                                    const vec3& normal_vector, const bool outside, const double u,
                                                    const double v) const {
    double n1, k1, n2, k2;
    this->get_refractive_indices(outside, n1, k1, n2, k2);

    half_vector = sample_half_vector(normal_vector, get_alpha(u, v));

    vec3 refracted_vector = refract_vector(incident_vector, -half_vector, n1 / n2);

    // TODO: Can share this with TransparentMaterial...
    vec3 F_r = vec3(1);
    if (refracted_vector.length_squared() != 0) {
        double i_dot_h = -dot_vectors(incident_vector, half_vector);
        F_r = Reflectance(i_dot_h, n1, 0, n2, 0, u, v);
    }

    bool is_reflected;
    transparent_fresnel_irradiance(weighting, is_reflected, F_r);

    if (is_reflected) {
        return reflect_vector(incident_vector, half_vector);
    }

    return refracted_vector;
}

BrdfData TransparentMicrofacetMaterial::sample(const Hit& hit, const double u, const double v) const {
    if (sample_transparency_map(u, v)) {
        return sample_transparent_ray(hit, u, v);
    }
    BrdfData brdf_data;

    vec3 half_vector;
    vec3 weighting;
    brdf_data.outgoing_vector =
        sample_outgoing(half_vector, weighting, hit.incident_vector, hit.normal_vector, hit.outside, u, v);
    // TODO; Technically, this is wrong... But I don't think it matters since it is still specular
    brdf_data.type = ReflectionType::TRANSMITTED;

    double cosine_factor =
        dot_vectors(hit.incident_vector, half_vector) /
        (dot_vectors(hit.incident_vector, hit.normal_vector) * dot_vectors(half_vector, hit.normal_vector));
    brdf_data.brdf_over_pdf =
        G(half_vector, hit.normal_vector, hit.incident_vector, brdf_data.outgoing_vector, get_alpha(u, v)) *
        cosine_factor * weighting;
    brdf_data.pdf = 0; // Cannot sample a dirac distribution, so we set it to 0.
    return brdf_data;
}

double TransparentMicrofacetMaterial::brdf_pdf(const vec3&, const vec3&, const vec3&, const double,
                                               const double) const {
    return 0.0; // Cannot sample a dirac distribution, so we set it to 0.
}
