.. image:: MalePedigreeToolbox/gui/assets/logo.png
   :alt: Male Pedigree Toolbox
   :width: 450

Male pedigree toolbox
=====================

This is a collection of functionalities for the analysis of male pedigrees based on Y-chromosomal markers. Here follows
a short overview of functionalities:


* Generational distance calculations between all individuals in a pedigree.
* Number of mutations between all alleles for all markers in a pedigree.
* Infer alleles and mutation events in pedigrees and draw these pedigrees.
* Cluster alleles/individuals based on mutation distance between them
* Calculate the probability of each generational distance between two individuals exactly from marker mutation rates.

Contents
--------


* Installing

  * `Executables <#download-executable>`_
  * `Python package installation <#clone-and-pip-install>`_
  * `Execute from main script <#execute-from-main>`_

* Running

  * Pedigree investigatioN

    * `Meiotic distances <#meiotic-distances-in-pedigrees-distance>`_
    * `Counting mutations between alleles <#counting-mutations-between-alleles-of-markers-mut_diff>`_
    * `Inferring pedigree mutation events <#infering-pedigree-mutation-events-ped_mut_graph>`_
    * `Clustering alleles <#clustering-alleles-based-on-mutation-distance-dendrograms>`_
    * `Run it all <#run-all-the-above-commands-in-tandem-all>`_

  * Generational distance prediction

    * `Predict generational distance <#predict-generational-distance-predict>`_

* `Full example <#full-example>`_

Installing:
===========

Download executable
-------------------

The easiest way of using the Male pedigree toolbox is by using the precompiled executables that have been created for
linux and windows. Unfortunately there is no executable for mac available. The downside of these executables is that it
takes a long time for them to start up (around 20 seconds). There is a gui and command line executable available.

In order for inferring pedigree mutations to work properly https://graphviz.org/ is required. You will need to add Graphiz
to your system path or add the Graphiz directory inside of the MalePedigreeToolbox folder. Graphiz is included in the executables.

Clone and pip install
^^^^^^^^^^^^^^^^^^^^^

The repository can also be installed with pip for convenient command line acces. This also allows you to start the
graphical user interface from the command line. In order for the tool to be able to start python 3.11 or higher is
required

Installing with pip is as simple as :

.. code-block::

   $ pip install male-pedigree-toolbox

This will install this toolbox as a python package and make it available on the command line. Now check that the
command line interface of the toolbox is properly installed:

.. code-block::

   # print the current version, this is an example the number will differ
   $ mpt --version
   MalePedigreeToolbox 0.1.2

You can check the same for the GUI. This command should start up a GUI.

.. code-block::

   $ mpt_gui

Execute from main
^^^^^^^^^^^^^^^^^

In case the executable does not work, and you don't want to pip-install the package. You can always clone the GitHub
repository and execute the main.py script:

.. code-block::

   $ clone https://github.com/genid/MalePedigreeToolbox.git
   $ python main.py --version
   MalePedigreeToolbox v0.1.0-beta

Or navigate into the `gui <./MalePedigreeToolbox/gui>`_ folder and execute the main_gui.py script:

.. code-block::

   $ python main_gui.py

Keep in mind that the following python packages are required as well as python 3.11 or higher:


* pandas
* numpy
* statsmodels
* scipy
* matplotlib
* sklearn
* scikit-learn
* tqdm
* openpyxl
* graphviz

This package is required for the gui:


* nicegui
* pywebview (optional: runs the GUI in its own window; without it the GUI opens in the web browser)

All of these packages can be installed with pip:

.. code-block::

   # one at a time
   $ pip install <package name>
   # or all at once
   $ pip install -r requirements.txt

Running
=======

There are a number of different functionalities that can be used from this toolkit. Here follows an explanation for each
of these functionalities with some example in and outputs. The examples are for the command line but the same applies
for the inputs of the GUI unless stated otherwise. Alternatively you can always make use of -h or --help to get an
overview of all options available for a certain subcommand. The example data used and demonstrated can be downloaded from the `examples <./examples>`_ folder. The commands are in order since data from previous commands feed into later ones. If you follow the examples in order you should be able to run all commands using the example and generated data.

Pedigree investigation functions
--------------------------------

These are commands that can be used to investigate pedigrees in a number of ways. 

Meiotic distances in pedigrees (distance)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Calculate distances between all individuals in the provided pedigrees. The pedigrees need to be in Trivial
Graph Format (tgf). The command can calculate the distances between all individuals in a pedigree.

Example command:

.. code-block::

   $ mpt distances -t ./examples/Mutation_rate_example/tgf -o output_folder -n FamilyX

This will create a comma separated values (csv) file containing the generational distance between all individuals for
each pedigree, ``output_folder/distances/FamilyX_distances.csv``.

Every command takes ``-n/--run_name`` (default: the name of the output folder); all output files start with it.
Each command writes into its own subfolder of the output folder (``distances``, ``pairwise_mutations``,
``pedigree_mutations``, ``dendrograms``, ``generational_distance``), with the same layout when run through ``all``.
Log files go to ``logs``. ``pedigree_mutation`` and ``all`` analyse several pedigrees at the same time
(``-th/--threads``, default: the number of CPU cores, at most 8); the results are the same as with ``-th 1``.

Counting mutations between alleles of markers (mut_diff)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Get the number of mutations between all alleles for all markers in pedigrees. The input for this command is an alleles
file. This is a .csv file that contains the alleles for each marker of one or more pedigrees. An Example of an alleles
file can be found at Alleles_example.csv <./examples/Mutation_rate_example/Alleles_example.csv>`_. The number of alleles does not have
to be 6. Optionally the distances between all individuals of the different pedigrees can be provided
(this can be generated with the `distance <#meiotic-distances-in-pedigrees-distance>`_ command).

Example command:

.. code-block::

   $ mpt pairwise_mutation -af ./examples/Mutation_rate_example/Alleles_example.csv -df output_folder/distances/FamilyX_distances.csv -o output_folder -n FamilyX -pf

The output files are in ``output_folder/pairwise_mutations``: ``FamilyX_mutations_full.csv``,
``FamilyX_mutations_summary.csv``, ``FamilyX_differentiation.csv`` (with ``-df``) and ``FamilyX_mutations_per_pair.csv``
(with ``-pf``).
This always results in at least 2 files. Firstly, a full output file containing the number of mutations that occured
between all individuals of a pedigree for all markers for each allele. Secondly, a summary output file that takes the mutations for
all markers together and shows the number of mutations between all individuals of a pedigree. If a distance file was
specified then a percentage of mutation is calculated for each number of meiosis present in the provided pedigrees. The -pf
flag can be specified as well to generate an input file for the
`prediction <#predict-generational-distance-predict>`_ command.

Infering pedigree mutation events (ped_mut_graph)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Infer alleles and mutation events for pedigrees containing individuals with unknown alleles. The input for this command
is an alleles file (for an example see the `mut_diff <#counting-mutations-between-alleles-of-markers-mut_diff>`_
description) and a folder containing pedigrees in .tgf format.

Example command:

.. code-block::

   $ mpt pedigree_mutation -af ./examples/Mutation_rate_example/Alleles_example.csv -t ./examples/Mutation_rate_example/tgf -o output_folder

This will generate a pedigree for each marker containing the number of mutations that occured between descendants in the
pedigree. It will also contain an overview graph for each pedigree where all unique sets of alleles get their own color.
Each pedigree also gets a file with mutation rates for each marker based on that pedigree. Finally, a file that summarizes
all these mutation rates for all pedigrees is also generated.


.. image:: ./examples/marker_example.png
   :target: ./examples/marker_example.png
   :alt: plot

*Example of a pedigree for a certain marker with inferred mutation locations. The number at the edge indicates the number
of mutations the color indicates where this mutation could have occured, since these mutations are annotated at the
first place that they could have occured.*


.. image:: ./examples/all_marker_example.png
   :target: ./examples/all_marker_example.png
   :alt: plot

*Example of the same pedigree for all markers. Here Each unique allele gets a unique color. A .csv file acompanies this
file giving information on what marker mutated on what edge. All edges where mutations occured have an id together with
the number of mutations that occured. Keep in mind that these mutations are placed at the first edge they
could have occured.*

Clustering alleles based on mutation distance (dendrograms)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Identify likely related individuals based on the mutation distance of the alleles of measured markers. The input for
this functionality is full list of mutation distances between all markers for all alleles (this can be generated with
the `mut_diff <#counting-mutations-between-alleles-of-markers-mut_diff>`_ command). For examples of mutation rates files and mutation rates for a number of marker combinations see the `Mutation_rates_for_dendrograms <./examples/Mutation_rates_for_dendrograms>`_ folder. Additionally, for more
accurate results you can also provide the mutation rates for all markers in a separate file. You can either define the
number of clusters yourself or let the program calculate the optimal number using silhouette score to measure how
good the clustering is.

Example command:

.. code-block::

   $ mpt dendrograms -fm output_folder/pairwise_mutations/FamilyX_mutations_full.csv -mr ./examples/Dendrogram_pedigree_example/example_mutation_rate.csv -o output_folder

This will produce a dendrogram (PDF) for each pedigree present in the full
mutation distances file. The PDF gets wider with the number of men, so names stay readable when zooming in on large
pedigrees (``dendrograms/<pedigree>/<pedigree>_dendrogram.pdf``). Besides that text files are provided that contain the clusters, in order to easily get all the individuals of a certain cluster.

Run all the above commands in tandem (all)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

There is a command to run all the above functionalities in order where files created from one command are used as inputs
for others. This requires at the minimum a folder with .tgf files and an alleles file to run.

Example command:

.. code-block::

   $ mpt all -af ./examples/Mutation_rate_example/Alleles_example.csv -t ./examples/Mutation_rate_example/tgf -mr ./examples/Dendrogram_pedigree_example/example_mutation_rate.csv -o output_folder -pf

Pedigree prediction functions
-----------------------------

Predict the generational distance between two individuals based on the number of mutations one individual has compared to
another.

Predict generational distance (predict)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Calculates the probability of each generational distance between two individuals from the number of mutations between
them for a set of markers. Give the mutation rate file of your markers and the largest generational distance you want
to consider (``-g``, default 50). The rate file has one row per marker with the columns ``Marker``, ``Copies`` (number of
copies of the marker, optional, default 1) and ``Prob_0``, ``Prob_1`` and ``Prob_2``: the probability per meiosis of no
mutation, a one-step and a two-step mutation of the marker as a whole. As in MatchY, the mutation rate of a multi-copy
marker is converted to a rate per copy with ``1 - (1 - rate) ^ (1 / copies)``, keeping the share of two-step
mutations. Rate files of common marker sets are in the
`Mutation_rates_for_simulations <./examples/Mutation_rates_for_simulations>`__ folder. Older rate files with one row
per copy (``<marker>_a``, ``<marker>_b``, ...) are still accepted and read as per-copy rates.

The probability of every distance from 1 to ``-g`` is calculated exactly from the mutation rates, assuming all distances are equally likely
beforehand. Empty cells in the input file are treated as missing data and left out of the calculation for that pair.
The column ``markers used`` shows how many markers each prediction is based on.

The input file can be generated from an alleles file with the ``-pf`` option of the
`mut_diff <#counting-mutations-between-alleles-of-markers-mut_diff>`_ command.

.. code-block::

   $ mpt prediction -r ./examples/Mutation_rates_for_simulations/rates_YFP_RMplex_2stepmodel.xlsx -g 30 -i ./examples/example_predict.csv -o output_folder

The result is ``output_folder/generational_distance/<run name>_generational_distance.csv``.
