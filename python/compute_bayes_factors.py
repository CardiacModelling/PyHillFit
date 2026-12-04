import doseresponse as dr
import numpy as np
from glob import glob
import itertools as it
import os
import argparse
import sys
import multiprocessing as mp
from functools import partial


def compute_log_py_approxn(m, temp):
    print(temp)
    dr.define_model(m)  # model state is per-process, so set it here for multiprocessing workers
    drug,channel,chain_file,images_dir = dr.nonhierarchical_chain_file_and_figs_dir(m, top_drug, top_channel, temp)
    chain = np.loadtxt(chain_file, usecols=range(dr.num_params))
    num_its = chain.shape[0]
    total = 0.
    start = 0
    for it in range(start,num_its):
        temperature = 1  # approximating full likelihood
        temp_bit = dr.log_data_likelihood(responses, where_r_0, where_r_100, where_r_other, concs, chain[it, :], temperature, pi_bit)
        total += temp_bit
        if temp_bit == -np.inf:
            print(chain[it, :])
    answer = total / (num_its-start)
    if answer == -np.inf:
        print("ANSWER IS -INF")
    return answer


def interpret_bayes_factor(B12):
    """
    Two-line description of which model the Bayes factor B12 (model 1 vs model 2) favours and how strongly,
    on Jeffreys' scale (Jeffreys, Theory of Probability, 1961), with the same 3/10/100 thresholds as
    assemble_BFs.py: 1-3 barely worth mentioning, 3-10 substantial, 10-100 strong, >100 decisive.
    """
    if B12 >= 1:
        favoured, other, B = 1, 2, B12
    else:
        favoured, other, B = 2, 1, 1./B12
    if B <= 3:
        strength = 'barely worth mentioning'
    elif B <= 10:
        strength = 'substantial'
    elif B <= 100:
        strength = 'strong'
    else:
        strength = 'decisive'
    model_names = {1: 'model 1 (Hill fixed at 1)', 2: 'model 2 (Hill varies)'}
    return 'M{} is more likely than {}: B{}{} = {:.3g}\nEvidence is "{}" on Jeffreys\' scale'.format(
        model_names[favoured][1:], model_names[other], favoured, other, B, strength)


parser = argparse.ArgumentParser()
parser.add_argument("-nc", "--num-cores", type=int, help="number of cores to parallelise drug/channel combinations", default=1)
parser.add_argument("--capped-data", action='store_true', help="data have been capped to [0,100]%% inhibition: treat responses of exactly 0 or 100 as censored in the likelihood. It is an error for any response to lie outside [0,100] with this option. Without it, a plain Gaussian noise likelihood is used. Must match the setting used in PyHillTemp.py.", default=False)

requiredNamed = parser.add_argument_group('required arguments')
requiredNamed.add_argument("-d", "--drug", type=int, help="drug index", required=True)
requiredNamed.add_argument("-c", "--channel", type=int, help="channel index", required=True)
requiredNamed.add_argument("--data-file", type=str, help="csv file from which to read in data, in same format as provided crumb_data.csv", required=True)

if len(sys.argv)==1:
    parser.print_help()
    sys.exit(1)

args = parser.parse_args()

num_models = 2
model_pairs = it.combinations(range(1, num_models+1), r=2)
expectations = {}

dr.setup(args.data_file, capped=args.capped_data)

top_drug = dr.drugs[args.drug]
top_channel = dr.channels[args.channel]

num_expts, experiment_numbers, experiments = dr.load_crumb_data(top_drug, top_channel)

concs = np.array([])
responses = np.array([])
for i in range(num_expts):
    concs = np.concatenate((concs, experiments[i][:, 0]))
    responses = np.concatenate((responses, experiments[i][:, 1]))

where_r_0, where_r_100, where_r_other = dr.censoring_masks(responses, args.capped_data)

pi_bit = dr.compute_pi_bit_of_log_likelihood(where_r_other)
num_pts = where_r_other.sum()
# Only run from the main process, not in each multiprocessing worker
if __name__ == "__main__":
    for m in range(1, num_models+1):
        dr.define_model(m)

        temps = (np.arange(dr.n+1.)/dr.n)**dr.c
        num_temps = len(temps)
    
        if args.num_cores == 1:
            log_p_ys = np.zeros(num_temps)
            for i in range(num_temps):
                log_p_ys[i] = compute_log_py_approxn(m, temps[i])
        elif args.num_cores > 1:
            pool = mp.Pool(args.num_cores)
            log_p_ys = np.array(pool.map_async(partial(compute_log_py_approxn, m), temps).get(9999))
            pool.close()
            pool.join()
        print(log_p_ys)
        expectations[m] = float(dr.trapezium_rule(temps, log_p_ys))
        print(expectations)
    
    drug, channel, chain_file, images_dir = dr.nonhierarchical_chain_file_and_figs_dir(1, top_drug, top_channel, 1)
    bf_file = dr.bayes_factor_file(drug, channel)
    for pair in model_pairs:
        i, j = pair
        #print expectations[i], expectations[j]
        Bij = np.exp(expectations[i]-expectations[j])
        #print Bij
        #with open("{}_{}_BF.txt".format(drug,channel), "w") as outfile:
        #    outfile.write("{} + {}\n".format(drug,channel))
        #    outfile.write("B_{}{} = {}\n".format(i, j, Bij))
        #    outfile.write("B_{}{} = {}\n".format(j, i, 1./Bij))
        # the interpretation lines are '#' comments, so np.loadtxt (as in assemble_BFs.py) still reads just the number
        interpretation = interpret_bayes_factor(Bij)
        np.savetxt(bf_file, [Bij], footer=interpretation)
        print("{} + {}: {}".format(drug, channel, interpretation))
