#! /bin/bash

#run with bash run2.sh

g++ -o root_plot2 root_plot2.cpp `root-config --cflags --glibs`
./root_plot2
