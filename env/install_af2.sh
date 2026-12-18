python -m venv --system-site-packages /workspace/rfd/venv_af2
source /workspace/rfd/venv_af2/bin/activate
python -c "import torch,numpy;print('torch=='+torch.__version__);print('numpy=='+numpy.__version__)" > /workspace/rfd/pipc_af2.txt
echo 'nvidia-cudnn-cu12==8.9.7.29' >> /workspace/rfd/pipc_af2.txt
cat /workspace/rfd/pipc_af2.txt
PIP_CONSTRAINT=/workspace/rfd/pipc_af2.txt pip install --no-cache-dir -f https://storage.googleapis.com/jax-releases/jax_cuda_releases.html "jax[cuda12_pip]==0.4.20" dm-haiku dm-tree ml-collections ml_dtypes biopython mock tensorflow-cpu pyrosetta-installer
python -c "import pyrosetta_installer; pyrosetta_installer.install_pyrosetta()"
python -c "import jax, jaxlib; print('JAX OK', jax.__version__, jaxlib.__version__)"
python -c "import pyrosetta; pyrosetta.init('-mute all'); print('PYROSETTA OK')"
python -c "import tensorflow as tf, numpy; print('TF OK', tf.__version__, 'numpy', numpy.__version__)"
