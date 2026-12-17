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

This module calculates FAS for both simulated and observed timeseries.
"""
from __future__ import division, print_function

# Import Python modules
import os
import sys

# Import Broadband modules
import fas_gmsv
import install_cfg

class FAS(object):
    """
    Implement FAS analisys for the Broadband Platform
    """
    def __init__(self, i_r_stations, i_comparison_label=None, sim_id=0):
        """
        Initializes class variables
        """
        self.sim_id = sim_id
        self.r_stations = i_r_stations
        self.comp_label = i_comparison_label

    def run(self):
        """
        Run FAS analysis codes
        """
        print("FAS Calculation".center(80, '-'))

        install = install_cfg.InstallCfg.getInstance()
        sim_id = self.sim_id
        sta_base = os.path.basename(os.path.splitext(self.r_stations)[0])
        self.log = os.path.join(install.A_OUT_LOG_DIR, str(sim_id),
                                "%d.fas_%s.log" % (sim_id, sta_base))
        a_statfile = os.path.join(install.A_IN_DATA_DIR,
                                  str(sim_id),
                                  self.r_stations)
        a_tmpdir = os.path.join(install.A_TMP_DATA_DIR, str(sim_id))
        a_tmpdir_seis = os.path.join(a_tmpdir, "obs_seis_%s" % (sta_base))
        a_outdir = os.path.join(install.A_OUT_DATA_DIR, str(sim_id))
        a_outdir_fas = os.path.join(a_outdir, "FAS")

        # Calculate FAS for the calculated timeseries
        fas_gmsv.run_fas_seas(a_statfile, [a_outdir], [str(sim_id)],
                              a_outdir_fas, logfile=self.log,
                              temp_dir=a_tmpdir, verbose=True)

        # Create plots for calculated timeseries
        fas_gmsv.plot_fas_station_list_mode(a_statfile, a_outdir_fas,
                                            a_outdir_fas, comp_label=str(sim_id),
                                            verbose=True)

        # If this is a validation simulation, we can calculate FAS for
        # the observed timeseries and then generate comparison plots
        if self.comp_label is not None:

            # Calculate FAS For the observed timeseries
            fas_gmsv.run_fas_seas(a_statfile, [a_tmpdir_seis], ["obs"],
                                  a_outdir_fas, logfile=self.log,
                                  temp_dir=a_tmpdir, verbose=True)

            # Create plots for observed timeseries
            fas_gmsv.plot_fas_station_list_mode(a_statfile, a_outdir_fas,
                                                a_outdir_fas, comp_label="obs",
                                                verbose=True)

            # Create FAS comparison plots between observed and calculated seismograms
            fas_gmsv.plot_fas_comp_station_list_mode(a_statfile,
                                                     [a_outdir_fas, a_outdir_fas],
                                                     [str(sim_id), "obs"],
                                                     a_outdir_fas,
                                                     comp_label=str(sim_id),
                                                     verbose=True)

        print("FAS Calculation Completed".center(80, '-'))

if __name__ == '__main__':
    if len(sys.argv) < 4:
        print("Usage: %s station_list comparison_label sim_id" %
              (os.path.basename(sys.argv[0])))
        sys.exit(1)
    print("Testing Module: %s" % (os.path.basename(sys.argv[0])))
    ME = FAS(sys.argv[1], sys.argv[2], sim_id=int(sys.argv[3]))
    ME.run()
    sys.exit(0)
