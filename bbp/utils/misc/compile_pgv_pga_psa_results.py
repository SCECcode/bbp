#!/bin/env python3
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

This script scans timeseries and rd50 files and compiles information into a csv file
"""

from __future__ import division, print_function

# Import Python modules
import os
import sys
import argparse

# Import BBP tools
import bband_utils

def parse_arguments():
    """
    This function takes care of parsing the command-line arguments
    and asking the user for any missing parameters that we need
    """
    parser = argparse.ArgumentParser(description="Parses velocity, acceleration, "
                                     "and rd50 files to collect PGV/PGA/PSA.")
    parser.add_argument("--velocity-dir", "--vel-dir", dest="vel_dir",
                        help="input directory with velocity seismograms")
    parser.add_argument("--acceleration-dir", "--acc-dir", dest="acc_dir",
                        help="input directory with acceleration seismograms")
    parser.add_argument("--psa-dir", dest="psa_dir",
                        help="input directory with rd50 PSA files")
    parser.add_argument("--periods", dest="periods", required=True,
                        help="comma-separated list of periods")
    parser.add_argument("--station-list", "-s", dest="station_list", required=True,
                        help="station list for batch processing")
    parser.add_argument("--vel-suffix", dest="vel_suffix", default=".bbp",
                        help="suffix for velocity timeseries")
    parser.add_argument("--acc-suffix", dest="acc_suffix", default=".acc.bbp",
                        help="suffix for acceleration timeseries")
    args = parser.parse_args()

    return args

def get_timeseries_data(bbp_filename):
    """
    Return the maximum values of each of the horizontal components
    """
    h1_max = 0.0
    h2_max = 0.0

    bbp_file = open(bbp_filename, 'r')

    for bbp_line in bbp_file:
        # Skip empty lines and comments
        bbp_line.strip()
        if not bbp_line:
            continue
        if bbp_line.startswith("#") or bbp_line.startswith("%"):
            continue
        
        # Should be a line with data
        bbp_tokens = bbp_line.split()
        bbp_tokens = [bbp_token.strip() for bbp_token in bbp_tokens]
        bbp_tokens = [float(bbp_token) for bbp_token in bbp_tokens]
        h1_val = abs(bbp_tokens[1])
        h2_val = abs(bbp_tokens[2])

        # Keep the highest value for each of the components
        if h1_val > h1_max:
            h1_max = h1_val
        if h2_val > h2_max:
            h2_max = h2_val

    # All done
    bbp_file.close()

    return h1_max, h2_max
        
def get_psa_data(psa_filename, periods):
    """
    Read PSA data from input file and report the data for provided periods
    """
    # Open RotD50 file
    psa_data = {}
    psa_file = open(psa_filename, 'r')

    for psa_line in psa_file:
        # Skip empty lines and comments
        psa_line.strip()
        if not psa_line:
            continue
        if psa_line.startswith("#") or psa_line.startswith("%"):
            continue

        # Should be a line with data
        psa_tokens = psa_line.split()
        psa_tokens = [psa_token.strip() for psa_token in psa_tokens]
        psa_tokens = [float(psa_token) for psa_token in psa_tokens]
        psa_period = psa_tokens[0]

        # Check if this is the period we want
        if psa_period not in periods:
            continue

        # Add to list
        psa_data[psa_period] = psa_tokens

    # Done with this file
    psa_file.close()

    # Now compile list
    output_data = ""

    for period in periods:
        output_data = "%s,%1.7f,%1.7f" % (output_data,
                                          psa_data[period][1],
                                          psa_data[period][2])

    # Return psa data for this station
    return output_data

def main():
    """
    Compiles PGV/PGA/PSA information
    """
    args = parse_arguments()

    # Look for input folders
    if args.vel_dir:
        vel_dir = args.vel_dir
    else:
        vel_dir = ""

    if args.acc_dir:
        acc_dir = args.acc_dir
    else:
        acc_dir = ""

    if args.psa_dir:
        psa_dir = args.psa_dir
    else:
        psa_dir = ""

    # Get list of periods
    periods = args.periods
    periods = [period.strip() for period in periods.split(",")]
    periods = [float(period) for period in periods]

    # Prepare header
    output_header = "ID,stat,lat,lon,Y,X,Vs30(m/s),Rrup(km),Rjb(km),H1_PGA,H2_PGA,H1_PGV,H2_PGV"
    for period in periods:
        if period >= 1.0:
            output_header = "%s,H1_SA(%1.1f),H2_SA(%1.1f)" % (output_header, period, period)
        else:
            output_header = "%s,H1_SA(%g),H2_SA(%g)" % (output_header, period, period)

    # Print header
    print(output_header)

    # Now we work the station list
    station_list = args.station_list
    
    # Open station list
    input_file = open(station_list, 'r')

    # Process each station in the list
    for line in input_file:
        line = line.strip()
        if not line:
            continue
        if line.startswith("#") or line.startswith("%"):
            continue

        # Got a station
        tokens = line.split()
        if len(tokens) < 3:
            # Skip this line
            continue
        station_lon = tokens[0]
        station_lat = tokens[1]
        station_name = tokens[2]
        station_vs30 = tokens[3]

        # Create filenames for the input files
        vel_filename = os.path.join(vel_dir, "%s%s" % (station_name, args.vel_suffix))
        acc_filename = os.path.join(acc_dir, "%s%s" % (station_name, args.acc_suffix))
        psa_filename = os.path.join(psa_dir, "%s.rd50" % (station_name))

        # Collect PGV and PGA data from the timeseries
        pgv_h1, pgv_h2 = get_timeseries_data(vel_filename)
        pga_h1, pga_h2 = get_timeseries_data(acc_filename)

        # Convert pga from cm/s/s to g
        pga_h1 = pga_h1 / bband_utils.G2CMSS
        pga_h2 = pga_h2 / bband_utils.G2CMSS
        
        # Collect PSA data from the rd50 file
        psa_data = get_psa_data(psa_filename, periods)

        # Print what we have
        basic_data = "%s,%s,%s,%s,NaN,NaN,%s,NaN,NaN" % (station_name, station_name,
                                                         station_lat, station_lon,
                                                         station_vs30)
        # Get all PSA data
        #psa_line = ""
        #for period in periods:
        #    psa_line = "%s,%s" % (psa_line, psa_data[period])
        print("%s,%.7f,%.7f,%.7f,%.7f%s" % (basic_data, pga_h1, pga_h2,
                                            pgv_h1, pgv_h2, psa_data))

    # Close files
    input_file.close()

if __name__ == "__main__":
    main()
