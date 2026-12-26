# C++ Pathtracing

This project implements Monte Carlo Pathtracing and is written in C++, with the aim of creating realistic renders.


### Objects

Multiple kinds of primitives such as spheres, planes, rectangles, and triangles are implemented. Additionally, complex objects consisting of multiple triangles/quads can be specified in a .obj file using the Wavefront OBJ format. These objects can consist of a large amount of primitives, enabled by the implementation of a Bounding Volume Hierarchy (BVH) datastructure.


### Materials

This project includes multiple different material models, including but not limited to diffuse materials, reflective materials, transparent materials, and microfacet materials. Some media are also implemented, allowing the modelling of homogenous scattering media such as clouds, as well as clear media like coloured glass. Specular materials can also have a thin film coating, resulting in thin-film interference. UV mapping is also supported, allowing the use of complex textures for albedo, roughness, as well as light emission colour & strength.


### Denoising

In order to reduce the noise level of the resulting image, two different denoising algorithms with configurable parameters are available: À-trous wavelet denoising, as well as median filtering. The former is more suitable for gaussian noise, while the latter is better at reducing fireflies. Both methods introduce bias in the final image.


### Example scenes
Below are a few different example scenes, showcasing different objects and materials in a cornell box-like scene.

The directory `scenes/example/` defines a simple scene, showcasing some different material types and primitive objects. This scene includes diffuse surfaces, coloured glass, frosted glass, metallic gold, and a reflective surface. The resulting image was also denoised in order to reduce the variance, at the cost of introducting some bias.

| ![Denoised](images/example_denoised.png) | ![Raw output](images/example.png) |
|------------------------------------------|-----------------------------------|

**Left:** Denoised image
**Right:** Raw image


#### Other example images
| ![Example 1](images/Example1.png) | ![Example 2](images/Example2.png)   |
|:----------------------------------:|:----------------------------------:|
|             Example 1              |             Example 2              |
| ![Example 3](images/Example3.png) | ![Example 4](images/Example4.png) |
|             Example 3              |             Example 4              |
| ![Example 5](images/thin_film_bubbles.png) | |
|             Example 5              |


## Usage

#### Main program
To run the raytracing program and generate an image, execute the shell script `main.sh` file:

```
usage: main.sh [-h] [--name NAME] [--scene_directory DIRECTORY]

options:
  -h, --help                            show this message
  -n, --name <name>                     the name of the generated image, default 'result.png'
  -s, --scene_directory <directory>     path to the scene directory, default scenes/example
```

This scripts wraps two separate binaries, `pathtracer` and `denoiser`. While they can be executed on their own,
the intended entrypoint is this `main.sh` script.

##### Pathtracer
Program that reads the settings/scene files in the scene directory and performs the raytracing.
This program writes data to files in `temp` continuously, which can be converted to image data by the
provided `to_png.py` python utility.

```
Usage: pathtracer <scene_directory>

positional arguments:
   scene_directory                  path to the scene directory (relative to main project directory)
```


##### Denoiser
Program that reads the settings file in the scene directory, as well as the data in the `temp` directory,
and denoises the image data.
This program writes the denoised image data to a file in `temp`, which can be converted to image data by the
provided `to_png.py` python utilty.

```
Usage: denoiser <scene_directory>

positional arguments:
   scene_directory                  path to the scene directory (relative to main project directory)
```

##### Building

Before running the program, it needs to be built. This is done using CMake, and can be performed by simply executing the `build.sh` script:

```
usage: build.sh [-h] [--clean]

options:
  -h, --help              show this message
  -c, --clean             cleans the build directory before building
```

This project can also be built in a Docker container, which includes all required dependencies. It can be built using the following command:

```
docker build -t pathtracing .
```

The recommended way of running the container is executing the `run_in_docker.sh` script, which passes all command-line arguments to the `main.sh` script inside the docker container. The `images/` directory is mounted with read-write permissions inside the container, so files in this directory **can** get overwritten. Other directories are mounted as read-only.

#### Utilities

##### get_map.py

`get_map.py` is a utility program used for turning images into UV-maps for different kinds of material properties, for example albedo.

```
usage: get_map.py [-h] [-m MODE] in_file out_file

positional arguments:
  in_file               input file path, relative to the project directory
  out_file              output file path, relative to the project directory

options:
  -h, --help            show this help message and exit
  -m MODE, --mode MODE  which mode to use, available modes are: 'albedo', 'transparency', and 'opacity'
```

#### to_png.py

`to_png.png` is a utility program used to convert the raw image data from the Pathtracing program into a proper image format. Can be used while the Patracing program is running in order to view progress.

```
usage: to_png.py [-h] --name NAME --scene_directory SCENE_DIRECTORY

options:
  -h, --help            show this help message and exit
  --name NAME           name of the resulting image.
  --scene_directory SCENE_DIRECTORY
                        path to the scene directory, relative to the main project directory.
```


### Limitations

This project does not explicitly support transparent objects intersecting eachother, and their inclusion can result in inaccurate results.

Furthermore, this project was tested and compiled on MacOS using the clang compiler, and is not guaranteed to work on other platforms or with other compilers.


### References

This repository uses the following JSON implementation for loading scenes and settings:
Lohmann, N. (2025). JSON for Modern C++ (Version 3.12.0) [Computer software]. https://github.com/nlohmann
