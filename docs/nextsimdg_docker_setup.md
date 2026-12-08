# Setting Up nextsim with Docker

This guide describes how to build and run the classic nextsim model using Docker on a local machine.

## 1. Clone the nextsim Repository

```bash
git clone https://github.com/nansencenter/nextsim.git
```

## 2. Build the Docker Image

```bash
cd nextsim
docker build . -t nextsim
```

## 3. Apple Silicon (M1/M2/M3/M4) Warning

```text
InvalidBaseImagePlatform: Base image nansencenter/nextsim_base:latest
was pulled with platform "linux/amd64", expected "linux/arm64"
for current build
```

Build using AMD64:

```bash
docker build --platform linux/amd64 . -t nextsim
```

## 4. Prepare Mesh and Data Directories

The model requires `/mesh` and `/data` directories containing mesh files, projections, forcing data, and initialization files.

## 5. Linking Mesh Files

```bash
docker run --rm \
    -v /Data/sim/:/Data/sim/ \
    -v /home/user/nextsim/mesh:/mesh \
    nextsim \
    link_meshes.sh /Data/sim/data/mesh /mesh
```

## 6. Linking Data Files

```bash
docker run --rm \
    -v /Data/sim/:/Data/sim/ \
    -v /Data/nextsimf/:/Data/nextsimf/ \
    -v /home/user/nextsim/data:/data \
    nextsim \
    link_data.sh /Data/sim/data /Data/nextsimf/data /data
```

## 7. Docker Volume Mounts

Example:

```bash
-v /home/user/nextsim/data:/data
```

| Host | Container |
|--------|-----------|
| /home/user/nextsim/data | /data |

## 8. Local Directory Layout

```text
/Users/jonhei/sim/nextsim/mesh
/Users/jonhei/sim/nextsim/data
```

## 9. Required Mesh Directory Contents

The directory pointed to by `$NEXTSIM_MESH_DIR` should contain:

- mesh files (`*.msh`)
- stereographic projection files (`*.mpp`)

## 10. Required Data Directory Contents

The directory pointed to by `$NEXTSIM_DATA_DIR` should contain:

- NetCDF forcing data
- initialization files
- observational datasets
- drifter data

## 11. Running nextsim Inside Docker

```bash
docker run -it --rm \
 --security-opt seccomp=unconfined \
 -v $HOME/src/nextsim/:/nextsim \
 -v $HOME/src/nextsim/data:/data \
 -v $HOME/src/nextsim/mesh:/mesh \
 -v $HOME/src/nextsim/config-files:/config-files \
 -v /Volumes/Mini_Me/experiments:/output \
 -v /Volumes/Mini_Me/:/input \
 nextsim \
 mpirun --oversubscribe --allow-run-as-root \
 -np $2 \
 /nextsim/model/bin/nextsim.exec \
 --config-files=/$1
```

## Mounted Directories

- `/data`: initial conditions (e.g. CS2SMOS)
- `/mesh`: mesh and projection files
- `/config-files`: model configuration files
- `/output`: simulation output
- `/input`: atmospheric and ocean forcing

## Suggested Location

```text
nextsim/docs/docker_setup.md
```
