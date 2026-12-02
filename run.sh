#! /bin/bash

#run with bash run.sh

g++ -o root_plot root_plot.cpp `root-config --cflags --glibs`
./root_plot
