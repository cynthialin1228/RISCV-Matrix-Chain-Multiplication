# Constraints
- Maximum number of matrices (N): 16
- Maximum dimension of matrices (D): 64
- Maximum value of matrices (V): 128

# How to Reproduce
## Docker
- Download [image file](https://drive.google.com/file/d/13NxiCI_7gGILpclo9VeVx8y5Dtk2WVMa/view?usp=sharing) and extract it to .tar file (Size ~26GB after extraction)
```
docker load –input <path to extracted .tar file>
mkdir workspace
```
- Create a local workspace directory wherever you like.
- Copy the local absolute path of the workspace directory.
```
docker run -it --name <any_self_defined_container_name> -v <local_absolute_path>:/workspace ca_env:riscv64gc-multilib_path bash
```

## Environment
```
docker start –i <docker_name>
mkdir workspace/<directory_name>
cd workspace/<directory_name>
```

## Clone this repo
```
git clone <this repo>
```

## Compile and Generate Result
```
make g++_final
make gem5_public_all 
```

## Test the Result and Performance
```
make testbench_public
make score_public
```