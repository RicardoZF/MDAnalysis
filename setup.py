from setuptools import setup, find_packages


def readme():
    with open('README.md') as f:
        return f.read()


setup(name='MDAnalysis',
      version='0.0.1',
      long_description=readme(),
      description='An analyzing MD trajectory tool.',
      url='',
      author='Zhou XF, Zheng LZ',
      # author_email='zhenglz@outlook.com',
      # license='GPL-3.0',
      packages=find_packages(),
      install_requires=[
          'numpy',
          'mdtraj==1.9.7',
          'matplotlib',
          'scikit-learn',
      ],
      include_package_data=True,
      zip_safe=False,
      python_requires='>=3.6',
      )
