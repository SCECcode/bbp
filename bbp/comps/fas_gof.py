#!/usr/bin/env python3
"""
BSD 3-Clause License

Copyright (c) 2026, University of Southern California
All rights reserved.

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

3. Neither the name of the copyright holder nor the names of its
   contributors may be used to endorse or promote products derived from
   this software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

Generates FAS GoF plot
"""
from __future__ import division, print_function

# Import Python modules
import os
import sys
import numpy as np

# Import Broadband modules
import bband_utils
import plot_config
from fas_gof_cfg import FASGofCfg
from install_cfg import InstallCfg
from station_list import StationList
from PlotGOF import PlotGoF

# Import Pynga and its utilities
import pynga.utils as putils

# Import the GMSV Toolkit codes
import fas_gof_gmsv

def read_bbp_dt(bbp_file):
    """
    Reads BBP file and returns the DT
    """
    # Pick DT from these files
    bbp_dt = None
    input_file = open(bbp_file)
    for line in input_file:
        line = line.strip()
        if line.startswith("#") or line.startswith("%"):
            continue
        # Got to first timestamp. Now, pick two consecutive
        # timestamps values
        bbp_t1 = float(line.strip().split()[0])
        bbp_t2 = float(next(input_file).strip().split()[0])
        # Subtract the two times
        bbp_dt = bbp_t2 - bbp_t1
        # All done!
        break
    input_file.close()

    if bbp_dt is None:
        raise bband_utils.ParameterError("Cannot find DT in %s!" %
                                         (bbp_file))

    return bbp_dt

class FASGof(object):
    """
    This class generates GOF plots for the FAS data
    """

    def __init__(self, i_r_srcfile, i_r_stations,
                 i_comparison_label, method,
                 cutoff=None, sim_id=0):
        """
        Initialize class instance variables
        """
        self.sim_id = sim_id
        self.r_srcfile = i_r_srcfile
        self.r_stations = i_r_stations
        self.method = method.lower()
        self.comp_label = i_comparison_label
        self.max_cutoff = cutoff
        self.install = None
        self.config = None
        self.src_keys = None

    def run(self):
        """
        This function in the main entry point for this module.
        It runs the fas gof component.
        """
        print("FAS GoF".center(80, '-'))

        # Initialize basic variables
        self.install = InstallCfg.getInstance()
        self.config = FASGofCfg()
        install = self.install
        config = self.config
        sim_id = self.sim_id
        sta_base = os.path.basename(os.path.splitext(self.r_stations)[0])

        # Input, tmp, and output directories
        a_outdir = os.path.join(install.A_OUT_DATA_DIR, str(sim_id))
        a_tmpdir = os.path.join(install.A_TMP_DATA_DIR, str(sim_id))
        a_outdir_fas = os.path.join(a_outdir, "FAS")

        # Source file, parse it!
        a_srcfile = os.path.join(install.A_IN_DATA_DIR,
                                 str(sim_id),
                                 self.r_srcfile)

        # Station file
        a_statfile = os.path.join(install.A_IN_DATA_DIR,
                                  str(sim_id),
                                  self.r_stations)

        # Calculate the FAS/EAS GoF
        fas_eas_gof = fas_gof_gmsv.FASEASGoF(comp_label="%s-%d" % (self.comp_label,
                                                                   sim_id),
                                             max_cutoff=self.max_cutoff)
        fas_eas_gof.run_fas_eas_gof(a_statfile, a_srcfile,
                                    a_outdir_fas, a_outdir_fas, a_outdir,
                                    acc_dir=a_outdir, acc_suffix=".acc.bbp",
                                    acc_prefix="%d." % (sim_id),
                                    sim_prefix=str(sim_id),
                                    obs_prefix="obs")

        # Generate GoF plot
        plot_title = ("FAS/EAS GOF Comparison between %s and simulation %d" %
                      (self.comp_label, sim_id))
        fas_gof_gmsv.plot_fas_eas_gof(plot_title, "%s-%d" % (self.comp_label, sim_id),
                                      a_outdir, a_outdir, max_cutoff=self.max_cutoff,
                                      colorset='single', method=self.method,
                                      verbose=True)

        # Calculate the FAS/SEAS GoF
        fas_seas_gof = fas_gof_gmsv.FASSEASGoF(comp_label="%s-%d" % (self.comp_label,
                                                                     sim_id),
                                               max_cutoff=self.max_cutoff)
        fas_seas_gof.run_fas_seas_gof(a_statfile, a_srcfile,
                                      a_outdir_fas, a_outdir_fas, a_outdir,
                                      acc_dir=a_outdir, acc_suffix=".acc.bbp",
                                      acc_prefix="%d." % (sim_id),
                                      sim_prefix=str(sim_id),
                                      obs_prefix="obs")

        # Generate GoF plot
        plot_title = ("FAS/SEAS GOF Comparison between %s and simulation %d" %
                      (self.comp_label, sim_id))
        fas_gof_gmsv.plot_fas_seas_gof(plot_title, "%s-%d" % (self.comp_label, sim_id),
                                       a_outdir, a_outdir, max_cutoff=self.max_cutoff,
                                       colorset='single', method=self.method,
                                       verbose=True)

        print("FAS GoF Completed".center(80, '-'))

if __name__ == "__main__":
    PROG_BASE = os.path.basename(sys.argv[0])
    if len(sys.argv) != 8:
        print("Usage: %s " % (PROG_BASE) +
              "source_file station_list magnitude "
              "comp_label method cut_off sim_id")
        sys.exit(1)
    print("Testing Module: %s" % (PROG_BASE))
    ME = FASGof(sys.argv[1], sys.argv[2], sys.argv[3],
                sys.argv[4], sys.argv[5],
                cutoff=int(sys.argv[6]),
                sim_id=int(sys.argv[7]))
    ME.run()
