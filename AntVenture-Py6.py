import sys
import numpy as np
import random
import pandas as pd
import time
import warnings
import os
from datetime import datetime
from scipy import stats
import matplotlib
matplotlib.use('QtAgg')  # Use QtAgg for PySide6
import matplotlib.pyplot as plt
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure

from PySide6.QtWidgets import *
from PySide6.QtCore import *
from PySide6.QtGui import *


warnings.filterwarnings('ignore')

##############
# model
##############

#Define model
def diacamma_model(N, Nf, D, time_sim, visco='NA', sugar='NA', behavior=1, terrain=0, method_sb="simple", n_sims=1, progress_callback=None):
    # TIME AND VOLUME
    t_sb = 10  # time to grab social bucket
    tt_t = 75  # time to grab trophallaxis
    v_sb = 10  # volume for social bucket ; v_t depends on tt_t and viscosity
    fed_vol = 10  # quantity to transfer in order to feed 1 ant
    # speed_t = 1  # walking speed trophallaxis
    # PROBABILITIES
    p_out = 0.1  # probability to go out and start exploring
    p_nest = 0.1  # probability go back to nest
    p_source = 0.2  # probability find food source
    p_feed_t = 0.1  # p_feed_sb not used, as it is directly computed in the model
    warning_message = "No errors found"
    if behavior not in range(0, 3):
        warning_message = "Behaviour is not defined."
        return None, warning_message
    Nn = N - Nf  # Number of nurses
    foragers = np.arange(0, Nf)
    # ---------------------------#
    #	Terrain modification	#
    # ---------------------------#
    p_drop_sb = 0.001 * (1 + terrain)
    speed_sb = 1 / (1 + terrain)
    dist_t = int(D)  # time needed to travel bw nest - source = distance/speed -- no need, speed_t = 1
    dist_sb = int(D / speed_sb)  # time needed to travel bw nest - source = distance/speed
    dist_both = int(D / speed_sb)  # use same speed as SB
    # -------------------------------#
    #	Volume & time modification	#
    # -------------------------------#
    if visco != 'NA':
        # ~ #amount liquid decrease with viscosity in tropha, not in SB
        # ~ v_t=round((vv_t-260*visco),1) # adapted from Fujioka etal 2023, -0.026 (for mL ~1-2mcL or Pa visco, for scale of ~10-20mcL or mPa use -260) adapted to viscosity instead of sugar = 22
        # ~ #drinking time decrease with increasing visco in tropha, not in SB
        # ~ t_t = int(tt_t-1.3259*visco*1000) #taking values from table 2 in F etal 2023, 1.3259 is for mPA, so we multiply PA*1000 ; can use [0.02411*np.exp(0.12629*60)]*1000 where x is sugar conc as proxy
        t_t = int(tt_t - 1.4 * visco * 1000)
        v_t = round((1 / (31.377 + 7043.306 * visco)) * t_t * 10, 1)  # multiply by 10 because the model works in 10muL
        #
        t_both = t_sb + t_t
        v_both = v_sb + v_t
        if v_t < 0 or t_t < 0:
            warning_message = "Viscosity (mPA) is too high, please choose a lower value."
            return None, warning_message
    elif sugar != 'NA':
        visco = (0.3074 * np.exp(7.29 * sugar)) / 1000  # divided to get PA
        t_t = int(tt_t - 1.4 * visco * 1000)
        v_t = round((1 / (31.377 + 7043.306 * visco)) * t_t * 10, 1)  # multiply by 10 because the model works in 10muL
        t_both = t_sb + t_t
        v_both = v_sb + v_t
        if v_t < 0 or t_t < 0:
            warning_message = "Sugar concentration is too high, please choose a lower value [0-1]."
            return None, warning_message
    else:
        warning_message = "Please introduce a value for either Viscosity (mPA) or Sugar (sugar concentration in range 0-1)."
        return None, warning_message
    # -----------------------#
    #	START: CREATE TABLE	#
    # -----------------------#
    feature_list = ["task", "behav", "where", "p_temp", "timing", "max_time", "fed", "naif", "qliquid"]
    dat = pd.DataFrame(0, index=np.arange(N), columns=feature_list)
    dat.loc[foragers, "task"] = 0  # forager
    dat.loc[Nf:, "task"] = 1  # nurse
    dat.loc[:, "behav"] = behavior  # 1=tropha; 0=SB
    results = np.zeros([int(time_sim / 10 + 1), 7])  # needs to be the same as vector below
    results[0] = [0, N, 0, 0, 0, 0, 0]
    vec_time = np.arange(0, time_sim + 1, 10)  # we do +1 to include 100
    t0 = time.time()
    fin_res = []
    for l in np.arange(0, n_sims):
        k = 0  # timing
        results[:] = 0
        results[:, 6] = int(l)
        dat.iloc[:, 2:] = 0
        for t in np.arange(1, time_sim + 1):
            # SELECT NAIF INDIVIDUALS DEPENDING ON WHERE
            Nf_in = np.where(dat.loc[foragers, ["where", "naif"]].sum(axis=1) == 0)[0]  # who is in nest and naif
            Nf_out = np.where((dat.loc[foragers, "where"] == 1) & (dat.loc[foragers, "naif"] == 0))[
                0]  # who is outside and naif
            Nf_source = np.where(dat.loc[foragers, "where"] == 2)[0]  # who is at the source
            Nf_ret = np.where(dat.loc[foragers, "where"] == 3)[0]  # who is going back to nest
            Nf_tropha = np.where(
                (dat.loc[foragers, "where"] == 0) & (dat.loc[foragers, "naif"] == 1) & (dat.loc[foragers, "behav"] == 1) & (
                        dat.loc[foragers, "qliquid"] > 0))[0]  # find foragers with liquid to share troph
            Nf_sb = np.where(
                (dat.loc[foragers, "where"] == 0) & (dat.loc[foragers, "naif"] == 1) & (dat.loc[foragers, "behav"] == 0) & (
                        dat.loc[foragers, "qliquid"] > 0))[0]  # find foragers with liquid to share SB
            Nf_trsb = np.where(
                (dat.loc[foragers, "where"] == 0) & (dat.loc[foragers, "naif"] == 1) & (dat.loc[foragers, "behav"] == 2) & (
                        dat.loc[foragers, "qliquid"] > 0))[0]  # find foragers with liquid to share tropha + SB
            #
            # -------------------------#
            # 1- ANTS INSIDE NEST phase#
            # -------------------------#
            # 1.1 see if naif go out
            if len(Nf_in) > 0:
                dat.loc[Nf_in, "p_temp"] = np.random.random(len(Nf_in)) - p_out  # random prob for all naives inside nest
                dat.loc[Nf_in, "where"] = np.where((dat.loc[Nf_in, "p_temp"] < 0), 1,
                                                   dat.loc[Nf_in, "where"])  # those that are negative, go outside
            # 1.2. informed empty ants go out
            temp = np.where(
                (dat.loc[foragers, "where"] == 0) & (dat.loc[foragers, "naif"] == 1) & (dat.loc[foragers, "qliquid"] == 0))[
                0]  # who is in nest, Informed (naif=1) & empty --> goes out
            for i in temp:
                if dat.loc[i, "behav"] == 1:  # if tropha
                    dat.loc[i, ["where", "timing"]] = [1,
                                                       -1]  # we put -1 because in the phase "outside", they will get +1 timing, so they will get at zero and the end of timestep
                elif dat.loc[i, "behav"] == 0:  # SB
                    dat.loc[i, ["where", "timing"]] = [1, -1]  # max time already in dist_sb/t mode
                else:  # both
                    dat.loc[i, ["where", "timing"]] = [1, -1]  # max time already in dist_sb/t mode]
            dat.loc[:, "p_temp"] = 0  # reboot proba to 0?
            # -------------------------------------------#
            # 2- TROPHALLAXIS & SOCIAL BUCKET INSIDE NEST#
            # -------------------------------------------#
            ######################
            # 2.1 - Trophallaxis  #
            ######################
            if len(Nf_tropha) > 0:
                Nempty = np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[0]
                if len(Nempty) > 0:  # if empty ants in nest
                    dat.loc[Nf_tropha, "p_temp"] = np.random.random(len(Nf_tropha)) - p_feed_t * len(Nempty) / N  # 1/feeding_time * probability to find empty ant; could be N/(area*something else). Makes up for time passing food & check max capacity
                    if len(np.where((dat.loc[Nf_tropha, "p_temp"] < 0) & (dat.loc[Nf_tropha, "qliquid"] >= fed_vol))[0]) > 0:
                        if len((np.where((dat.loc[Nf_tropha, "p_temp"] < 0) & (dat.loc[Nf_tropha, "qliquid"] >= fed_vol)))[0]) < len(Nempty):
                            temp = random.sample(sorted(Nempty), len((np.where((dat.loc[Nf_tropha, "p_temp"] < 0) & (dat.loc[Nf_tropha, "qliquid"] >= fed_vol)))[0]))  # we choose randomly which individual is fed with fed_vol
                            dat.loc[temp, "fed"] = 1  # those are fed
                            temp = np.where((dat.loc[Nf_tropha, "p_temp"] < 0) & (dat.loc[Nf_tropha, "qliquid"] >= fed_vol))
                            dat.loc[Nf_tropha[temp], "p_temp"] = 0
                            dat.loc[Nf_tropha[temp], "qliquid"] = dat.loc[Nf_tropha[temp], "qliquid"] - fed_vol
                        else:
                            dat.loc[Nempty, "fed"] = 1
                            dat.loc[Nf_tropha, "p_temp"] = 0
                            dat.loc[Nf_tropha, "qliquid"] = dat.loc[Nf_tropha, "qliquid"] - fed_vol
                    elif len(np.where((dat.loc[Nf_tropha, "p_temp"] < 0) & (dat.loc[Nf_tropha, "qliquid"] < fed_vol))[
                                 0]) > 0:  # if they have less qliquid than fed volume
                        temp = np.unique(np.random.choice(sorted(Nempty), len(
                            (np.where((dat.loc[Nf_tropha, "p_temp"] < 0) & (dat.loc[Nf_tropha, "qliquid"] < fed_vol)))[
                                0])))  # select how many indivs to feed
                        q_feed = dat.loc[Nf_tropha[(dat.loc[Nf_tropha, "p_temp"] < 0) & (
                                dat.loc[Nf_tropha, "qliquid"] < fed_vol)], "qliquid"].values[
                            len(temp) - 1]  # feed them with remaining stuff
                        dat.loc[temp, "fed"] = q_feed / fed_vol  # feed them with remaining stuff
                        dat.loc[temp, "fed"] = np.where((dat.loc[temp, "fed"] > 0.9), 1, dat.loc[
                            temp, "fed"])  # those fed more than 90% are considered full, --- simplified version, even if they have more than 1
                        dat.loc[Nf_tropha, "qliquid"] = np.where(
                            (dat.loc[Nf_tropha, "p_temp"] < 0) & (dat.loc[Nf_tropha, "qliquid"] < fed_vol), 0,
                            dat.loc[Nf_tropha, "qliquid"])  # individuals that passed liquid get to zero
                    dat.loc[:, "p_temp"] = 0  # reboot proba to 0
                    temp = 0
                    dat.loc[Nf_tropha, "qliquid"] = np.where((dat.loc[Nf_tropha, "qliquid"] < 0.1), 0, dat.loc[
                        Nf_tropha, "qliquid"])  # those with less than 10% are considered empty, just in case of miss-adjustment
            ############
            # 2.2 - SB  #
            ############
            if len(Nf_sb) > 0:
                Nempty = np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[0]
                if (len(Nempty) > 0):  # if empty ants in nest
                    n_feeds = np.random.choice(range(1, 4), len(Nf_sb), replace=True)
                    dat.loc[Nf_sb, "p_temp"] = np.random.random(len(Nf_sb)) - 1 / (2 / (
                            len(Nempty) / N) + 0.524 * n_feeds)  # We multiply prob by 1-3 randomly, but could fix this to X -- can be rewriten as len(Nempty)/(0.524*len(Nempty)*N + 2*n_feeds)
                    q_feed = np.random.random(len(Nf_sb))  # random percentatge of food to pass
                    q_feed = np.where(q_feed > 0.9, 1, q_feed)  # if they pass more than 90%, let's say they pass everything
                    q_feed *= dat.loc[Nf_sb, "qliquid"]  # determine quantity in liquid
                    dat.loc[Nf_sb, "qliquid"] = np.where((dat.loc[Nf_sb, "p_temp"] < 0), dat.loc[Nf_sb, "qliquid"] - q_feed,
                                                         dat.loc[Nf_sb, "qliquid"])  # individuals pass liquid
                    temp = np.sum(n_feeds[np.where(dat.loc[Nf_sb, "p_temp"] < 0)[0]])  # how many individuals are fed
                    if temp <= len(Nempty):
                        temp = np.random.choice(sorted(Nempty), temp,
                                                replace=False)  # choose them randomly among the pool of empty; cannot choose same indiv twice
                        dat.loc[temp, "fed"] += (np.repeat(
                            q_feed.iloc[np.where(dat.loc[Nf_sb, "p_temp"] < 0)[0]].values / n_feeds[
                                np.where(dat.loc[Nf_sb, "p_temp"] < 0)[0]], n_feeds[np.where(dat.loc[Nf_sb, "p_temp"] < 0)[
                                0]])) / fed_vol  # those are fed, we increase fed cell, according to the amount passed and divided by the total numbers of individuals engaged with each forager
                    else:
                        temp = Nempty  # choose them randomly among the pool of empty; cannot choose same indiv twice
                        dat.loc[temp, "fed"] += (np.repeat(
                            q_feed.iloc[np.where(dat.loc[Nf_sb, "p_temp"] < 0)[0]].values / n_feeds[
                                np.where(dat.loc[Nf_sb, "p_temp"] < 0)[0]],
                            n_feeds[np.where(dat.loc[Nf_sb, "p_temp"] < 0)[0]]))[0:len(
                            Nempty)] / fed_vol  # those are fed, we increase fed cell, according to the amount passed and divided by the total numbers of individuals engaged with each forager
                    ###################################
                    #	METHOD SB: COMPLEX VS SIMPLE  #
                    ###################################
                    if method_sb == "complex":
                        dat.loc[temp, "fed"] = np.where((dat.loc[temp, "fed"] > 0.9) & (dat.loc[temp, "fed"] < 1), 1,
                                                        dat.loc[
                                                            temp, "fed"])  # those fed more than 90%, but less than 1 are considered full
                        dat.loc[Nf_sb, "qliquid"] = np.where((dat.loc[Nf_sb, "qliquid"] < 0.1), 0, dat.loc[
                            Nf_sb, "qliquid"])  # those with less than 10% are considered empty
                        if (len(np.where(dat.loc[:, "fed"] > 1)[0]) > 0) & (len(
                                np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[
                                    0]) > 0):  # if some individuals are overfed and receivers available
                            temp = np.where(dat.loc[:, "fed"] > 1)[0]
                            q_feed = dat.loc[temp, "fed"] - 1
                            dat.loc[temp, "fed"] = 1
                            temp = np.random.choice(
                                sorted(np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[0]), len(q_feed),
                                replace=True)  # select a random ant to pass food
                            dat.loc[temp, "fed"] += np.sum(q_feed) / len(np.unique(temp))
                            dat.loc[temp, "fed"] = np.where(dat.loc[temp, "fed"] > 1, 1, dat.loc[
                                temp, "fed"])  # if some of them receive more than 1 of food, we set them to 1
                        elif (len(np.where(dat.loc[:, "fed"] > 1)[0]) > 0) & (len(
                                np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[
                                    0]) == 0):  # if last individuals are overfed
                            dat.loc[dat.loc[:, "fed"] > 1, "fed"] = 1
                    elif method_sb == "simple":
                        dat.loc[temp, "fed"] = np.where((dat.loc[temp, "fed"] > 0.9), 1, dat.loc[
                            temp, "fed"])  # those fed more than 90% are considered full, --- simplified version, even if they have more than 1
                    else:
                        warning_message = "please choose a method_sb: 'complex' or 'simple', default option is 'simple'"
                        return None, warning_message
                    dat.loc[Nf_sb, "qliquid"] = np.where((dat.loc[Nf_sb, "qliquid"] < 0.1), 0, dat.loc[
                        Nf_sb, "qliquid"])  # those with less than 10% are considered empty
                    dat.loc[:, "p_temp"] = 0  # reboot proba to 0
                    temp = 0
            ##################################
            #	Trophallaxis + SB together	 #
            ##################################
            if len(Nf_trsb) > 0:
                # comment: if ant have more than max liquid tropha, they do social bucket
                #			elif liquid is EQUAL or less than max liquid tropha, they do trophallaxis action.
                antsb = np.where(dat.loc[Nf_trsb, "qliquid"] > v_t)
                antt = np.where(dat.loc[Nf_trsb, "qliquid"] <= v_t)
                if len(antsb[0]) > 0:
                    Nempty = np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[0]
                    if len(Nempty) > 0:  # if empty ants in nest
                        n_feeds = np.random.choice(range(1, 4), len(Nf_trsb[antsb]), replace=True)
                        dat.loc[Nf_trsb[antsb], "p_temp"] = np.random.random(len(Nf_trsb[antsb])) - 1 / (2 / (
                                len(Nempty) / N) + 0.524 * n_feeds)  # We multiply prob by 1-3 randomly, but could fix this to X -- can be rewriten as len(Nempty)/(0.524*len(Nempty)*N + 2*n_feeds)
                        q_feed = np.random.random(len(Nf_trsb[antsb]))  # random percentatge of food to pass
                        q_feed = np.where(q_feed > 0.9, 1,
                                          q_feed)  # if they pass more than 90%, let's say they pass everything
                        q_feed *= dat.loc[Nf_trsb[antsb], "qliquid"]  # determine quantity in liquid
                        dat.loc[Nf_trsb[antsb], "qliquid"] = np.where((dat.loc[Nf_trsb[antsb], "p_temp"] < 0),
                                                                      dat.loc[Nf_trsb[antsb], "qliquid"] - q_feed, dat.loc[
                                                                          Nf_trsb[
                                                                              antsb], "qliquid"])  # individuals pass liquid
                        temp = np.sum(
                            n_feeds[np.where(dat.loc[Nf_trsb[antsb], "p_temp"] < 0)[0]])  # how many individuals are fed
                        if temp <= len(Nempty):
                            temp = np.random.choice(sorted(Nempty), temp,
                                                    replace=False)  # choose them randomly among the pool of empty; cannot choose same indiv twice
                            dat.loc[temp, "fed"] += (np.repeat(
                                q_feed.iloc[np.where(dat.loc[Nf_trsb[antsb], "p_temp"] < 0)[0]].values / n_feeds[
                                    np.where(dat.loc[Nf_trsb[antsb], "p_temp"] < 0)[0]], n_feeds[
                                    np.where(dat.loc[Nf_trsb[antsb], "p_temp"] < 0)[
                                        0]])) / fed_vol  # those are fed, we increase fed cell, according to the amount passed and divided by the total numbers of individuals engaged with each forager
                        else:
                            temp = Nempty  # choose them randomly among the pool of empty; cannot choose same indiv twice
                            dat.loc[temp, "fed"] += (np.repeat(
                                q_feed.iloc[np.where(dat.loc[Nf_trsb[antsb], "p_temp"] < 0)[0]].values / n_feeds[
                                    np.where(dat.loc[Nf_trsb[antsb], "p_temp"] < 0)[0]],
                                n_feeds[np.where(dat.loc[Nf_trsb[antsb], "p_temp"] < 0)[0]]))[0:len(
                                Nempty)] / fed_vol  # those are fed, we increase fed cell, according to the amount passed and divided by the total numbers of individuals engaged with each forager
                        ###################################
                        #	METHOD SB: COMPLEX VS SIMPLE  #
                        ###################################
                        if method_sb == "complex":
                            dat.loc[temp, "fed"] = np.where((dat.loc[temp, "fed"] > 0.9) & (dat.loc[temp, "fed"] < 1), 1,
                                                            dat.loc[
                                                                temp, "fed"])  # those fed more than 90%, but less than 1 are considered full
                            if (len(np.where(dat.loc[:, "fed"] > 1)[0]) > 0) & (len(
                                    np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[
                                        0]) > 0):  # if some individuals are overfed and receivers available
                                temp = np.where(dat.loc[:, "fed"] > 1)[0]
                                q_feed = dat.loc[temp, "fed"] - 1
                                dat.loc[temp, "fed"] = 1
                                temp = np.random.choice(
                                    sorted(np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[0]), len(q_feed),
                                    replace=True)  # select a random ant to pass food
                                dat.loc[temp, "fed"] += np.sum(q_feed) / len(np.unique(temp))
                                dat.loc[temp, "fed"] = np.where(dat.loc[temp, "fed"] > 1, 1, dat.loc[
                                    temp, "fed"])  # if some of them receive more than 1 of food, we set them to 1
                            elif (len(np.where(dat.loc[:, "fed"] > 1)[0]) > 0) & (len(
                                    np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[
                                        0]) == 0):  # if last individuals are overfed
                                dat.loc[dat.loc[:, "fed"] > 1, "fed"] = 1
                        elif method_sb == "simple":
                            dat.loc[temp, "fed"] = np.where((dat.loc[temp, "fed"] > 0.9), 1, dat.loc[
                                temp, "fed"])  # those fed more than 90% are considered full, --- simplified version, even if they have more than 1
                        else:
                            warning_message = "please choose a method_sb: 'complex' or 'simple', default option is 'simple'"
                            return None, warning_message
                        dat.loc[:, "p_temp"] = 0  # reboot proba to 0?
                        temp = 0
                        antsb = 0
                    Nempty = np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[0]
                elif len(antt[0]) > 0:
                    Nempty = np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[0]
                    if len(Nempty) > 0:  # if empty ants in nest
                        dat.loc[Nf_trsb[antt], "p_temp"] = np.random.random(len(Nf_trsb[antt])) - p_feed_t * len(
                            Nempty) / N  # 1/feeding_time * probability to find empty ant; could be N/(area*something else). Makes up for time passing food & check max_capacity
                        if len(np.where((dat.loc[Nf_trsb[antt], "p_temp"] < 0) & (dat.loc[Nf_trsb[antt], "qliquid"] >= fed_vol))[0]) > 0:  # if they have qliquid higher than fed volume
                            if len((np.where((dat.loc[Nf_trsb[antt], "p_temp"] < 0) & (dat.loc[Nf_trsb[antt], "qliquid"] >= fed_vol)))[0]) < len(Nempty):
                                temp = random.sample(sorted(Nempty), len((np.where((dat.loc[Nf_trsb[antt], "p_temp"] < 0) & (dat.loc[Nf_trsb[antt], "qliquid"] >= fed_vol)))[0]))  # we choose randomly which individual is fed with fed_vol
                                dat.loc[temp, "fed"] = 1  # those are fed
                                temp = np.where((dat.loc[Nf_trsb[antt], "p_temp"] < 0) & (dat.loc[Nf_trsb[antt], "qliquid"] >= fed_vol))
                                dat.loc[Nf_trsb[antt][temp], "p_temp"] = 0
                                dat.loc[Nf_trsb[antt][temp], "qliquid"] = dat.loc[Nf_trsb[antt][temp], "qliquid"] - fed_vol
                                Nempty = np.where((dat.loc[:, "fed"] < 1) & (dat.loc[:, "where"] == 0))[0]
                            else:
                                dat.loc[Nempty, "fed"] = 1
                                dat.loc[Nf_trsb[antt], "p_temp"] = 0
                                dat.loc[Nf_trsb[antt], "qliquid"] = dat.loc[Nf_trsb[antt], "qliquid"] - fed_vol
                        elif len(np.where(
                                (dat.loc[Nf_trsb[antt], "p_temp"] < 0) & (dat.loc[Nf_trsb[antt], "qliquid"] < fed_vol))[
                                     0]) > 0:  # if they have less qliquid than fed volume
                            temp = np.unique(np.random.choice(sorted(Nempty), len((np.where(
                                (dat.loc[Nf_trsb[antt], "p_temp"] < 0) & (dat.loc[Nf_trsb[antt], "qliquid"] < fed_vol)))[
                                                                                      0])))  # select how many indivs to feed
                            q_feed = dat.loc[Nf_trsb[antt][(dat.loc[Nf_trsb[antt], "p_temp"] < 0) & (
                                    dat.loc[Nf_trsb[antt], "qliquid"] < fed_vol)], "qliquid"].values[
                                len(temp) - 1]  # feed them with remaining stuff
                            dat.loc[temp, "fed"] = q_feed / fed_vol  # feed them with remaining stuff
                            dat.loc[temp, "fed"] = np.where((dat.loc[temp, "fed"] > 0.9), 1, dat.loc[
                                temp, "fed"])  # those fed more than 90% are considered full, --- simplified version, even if they have more than 1
                            dat.loc[Nf_trsb[antt], "qliquid"] = np.where(
                                (dat.loc[Nf_trsb[antt], "p_temp"] < 0) & (dat.loc[Nf_trsb[antt], "qliquid"] < fed_vol), 0,
                                dat.loc[Nf_trsb[antt], "qliquid"])  # individuals that passed liquid get to zero
                        dat.loc[:, "p_temp"] = 0  # reboot proba to 0?
                        temp = 0
                        antt = 0
                dat.loc[Nf_trsb, "qliquid"] = np.where((dat.loc[Nf_trsb, "qliquid"] < 0.1), 0, dat.loc[
                    Nf_trsb, "qliquid"])  # those with less than 10% are considered empty, just in case of miss-adjustment
            # ---------------------------------------------------------#
            # 3- ANTS OUTSIDE phase, exploring arena or going to source#
            # ---------------------------------------------------------#
            # 3.1 Naif ants outside
            if len(Nf_out) > 0:
                # go back to nest?
                dat.loc[Nf_out, "p_temp"] = np.random.random(len(Nf_out)) - p_nest  # probability to go back to nest
                dat.loc[Nf_out, "where"] = np.where((dat.loc[Nf_out, "p_temp"] < 0), 0, 1)  # those that go back to nest
                # find source?
                temp = np.where(dat.loc[Nf_out, "p_temp"] > 0)[0]  # those that are still outside
                Nf_out = Nf_out[temp]
                dat.loc[Nf_out, "p_temp"] = np.random.random(len(Nf_out)) - p_source  # probability to find source
                temp = np.where(dat.loc[Nf_out, "p_temp"] < 0)[0]  # those that get to source
                for i in Nf_out[temp]:
                    if dat.loc[i, "behav"] == 1:
                        dat.loc[i, ["where", "naif", "max_time", "fed"]] = [2, 1, t_t, 1]
                    elif dat.loc[i, "behav"] == 0:
                        dat.loc[i, ["where", "naif", "max_time", "fed"]] = [2, 1, t_sb, 1]
                    else:
                        dat.loc[i, ["where", "naif", "max_time", "fed"]] = [2, 1, t_both, 1]
                dat.loc[:, "p_temp"] = 0
                temp = 0
            # 3.2- for informed
            temp = np.where(
                (dat.loc[foragers, "timing"] == dat.loc[foragers, "max_time"]) & (dat.loc[foragers, "where"] == 1) & (
                        dat.loc[foragers, "naif"] == 1))[0]  # select those that ARRIVE to source
            for i in temp:
                if dat.loc[i, "behav"] == 1:
                    dat.loc[i, ["where", "timing", "max_time"]] = [2, 0,
                                                                   t_t]  # get into source (2), reboot timing and change max_time for trophallaxis or social bucket, they become fed too
                elif dat.loc[i, "behav"] == 0:
                    dat.loc[i, ["where", "timing", "max_time"]] = [2, 0, t_sb]
                else:
                    dat.loc[i, ["where", "timing", "max_time"]] = [2, 0, t_both]
            dat.loc[foragers, "timing"] = np.where((dat.loc[foragers, "where"] == 1) & (dat.loc[foragers, "naif"] == 1),
                                                   dat.loc[foragers, "timing"] + 1, dat.loc[
                                                       foragers, "timing"])  # who is outside and Informed, increase timing by 1
            dat.loc[:, "p_temp"] = 0  # reboot proba to 0?
            temp = 0
            # ---------------------------#
            # 4- ANTS AT THE SOURCE phase#
            # ---------------------------#
            if len(Nf_source) > 0:
                temp = np.where((dat.loc[Nf_source, "timing"] == dat.loc[Nf_source, "max_time"]))[
                    0]  # select those that are full --> do this with probability 1/temps_to_grab or 1/temps distance
                for i in Nf_source[temp]:
                    if dat.loc[i, "behav"] == 1:
                        dat.loc[i, ["where", "timing", "max_time", "qliquid"]] = [3, 0, dist_t,
                                                                                  v_t]  # return (3), reboot timing, max_time & qliquid for trophallaxis or social bucket, use 0 here, no +1 later
                    elif dat.loc[i, "behav"] == 0:
                        dat.loc[i, ["where", "timing", "max_time", "qliquid"]] = [3, 0, dist_sb, v_sb]
                    else:
                        dat.loc[i, ["where", "timing", "max_time", "qliquid"]] = [3, 0, dist_both, v_both]
                dat.loc[np.delete(Nf_source, temp), "timing"] += 1  # who is at source, increase timing by 1
                temp = 0
            # --------------------------------#
            # 5- ANTS GOING BACK TO NEST phase#
            # --------------------------------#
            if len(Nf_ret) > 0:
                temp = np.where((dat.loc[Nf_ret, "timing"] == dat.loc[Nf_ret, "max_time"]))[
                    0]  # select those that get back into the nest --> do this with probability 1/temps_to_grab or 1/temps distance
                for i in Nf_ret[temp]:
                    if dat.loc[i, "behav"] == 1:
                        dat.loc[i, ["where", "timing"]] = [0,
                                                           0]  # return (3), reboot timing, max_time & qliquid for trophallaxis or social bucket, use -1 bc we +1 later
                    elif dat.loc[i, "behav"] == 0:
                        dat.loc[i, ["where", "timing"]] = [0,
                                                           0]  # if we don't change max-time, is one change less when they go out again *** remove this change from top, except if we add randomnes... can be also personality like, each ant always same time, or random choice everytime
                        if random.random() < p_drop_sb * dist_sb:
                            dat.loc[i, "qliquid"] = 0
                        else:
                            pass
                    else:
                        dat.loc[i, ["where", "timing"]] = [0,
                                                           0]  # if we don't change max-time, is one change less when they go out again *** remove this change from top, except if we add randomnes... can be also personality like, each ant always same time, or random choice everytime
                        if random.random() < p_drop_sb * dist_both:
                            dat.loc[i, "qliquid"] -= v_sb
                        else:
                            pass
                dat.loc[np.delete(Nf_ret, temp), "timing"] += 1  # who is returning, increase timing by 1
                temp = 0
            if t in vec_time:
                k += 1
                results[k, 0] = np.sum(dat["fed"])  # number of fed ants
                results[k, 1] = len(np.where(dat.loc[:, "where"] == 0)[0])  # number of ants inside
                results[k, 2] = len(np.where((dat.loc[:, "where"] == 1) | (dat.loc[:, "where"] == 3))[0])  # ants outside
                results[k, 3] = len(np.where(dat.loc[:, "where"] == 2)[0])  # ants at source
                results[k, 4] = len(np.where(dat.loc[:, "naif"] == 1)[0])  # ants that visited the source
                results[k, 5] = t  # timestep
        res = pd.DataFrame(results, columns=["fed", "inside", "outside", "source", "informed", "time", "colony"])
        fin_res.append(res.copy())
        
        if progress_callback:
            progress = int((l + 1) / n_sims * 100)
            progress_callback(progress)  # ← CALL THE CALLBACK
            
    fin_res = pd.concat(fin_res)
    print(time.time() - t0)
    return fin_res, warning_message

#################
# application
#################

class MatplotlibCanvas(FigureCanvas):
    """Matplotlib canvas widget for embedding plots in Qt"""
    def __init__(self, parent=None, width=5, height=4, dpi=100):
        self.fig = Figure(figsize=(width, height), dpi=dpi)
        self.axes = self.fig.add_subplot(111)
        super(MatplotlibCanvas, self).__init__(self.fig)
        self.setParent(parent)
        self.setMinimumSize(400, 400)

class SimulationThread(QThread):
    """Worker thread for running simulations without freezing the GUI"""
    finished = Signal(object, str)
    progress = Signal(int)  # ← DEFINE THE SIGNAL
    
    def __init__(self, params):
        super().__init__()
        self.params = params
        
    def run(self):
        try:
            # Create a progress callback function that emits the signal
            def progress_callback(percent):
                self.progress.emit(percent)  # ← EMIT THE SIGNAL
        
            if self.params['use_sugar']:
                results, warning = diacamma_model(
                    N=self.params['N'],
                    Nf=self.params['Nf'],
                    D=self.params['D'],
                    time_sim=self.params['time_sim'],
                    sugar=self.params['value'],
                    terrain=self.params['terrain'],
                    behavior=self.params['behavior'],
                    method_sb=self.params['method_sb'],
                    n_sims=self.params['n_sims'],
                    progress_callback=progress_callback  # ← PASS THE CALLBACK
                )
            else:
                results, warning = diacamma_model(
                    N=self.params['N'],
                    Nf=self.params['Nf'],
                    D=self.params['D'],
                    time_sim=self.params['time_sim'],
                    visco=self.params['value'],
                    terrain=self.params['terrain'],
                    behavior=self.params['behavior'],
                    method_sb=self.params['method_sb'],
                    n_sims=self.params['n_sims']
                )
            self.finished.emit(results, warning)
        except Exception as e:
            self.finished.emit(None, str(e))

class AntVentureGUI(QMainWindow):
    def __init__(self):
        super().__init__()
        self.settings = QSettings("AntVenture", "Simulation")
        self.figure_canvas = None
        self.simulation_thread = None
        self.init_ui()
        self.load_settings()
        
    def init_ui(self):
        """Initialize the user interface"""
        self.setWindowTitle("AntVenture")
        self.setGeometry(241, 274, 900, 600)
        
        # Create central widget and main layout
        central_widget = QWidget()
        self.setCentralWidget(central_widget)
        main_layout = QHBoxLayout(central_widget)
        
        # Left panel - Parameters
        left_panel = QWidget()
        left_layout = QVBoxLayout(left_panel)
        left_panel.setMaximumWidth(400)
        
        # Working directory
        left_layout.addWidget(QLabel("Select Working Directory:"))
        dir_layout = QHBoxLayout()
        self.dir_edit = QLineEdit()
        self.dir_button = QPushButton("Browse")
        self.dir_button.clicked.connect(self.browse_folder)
        dir_layout.addWidget(self.dir_edit)
        dir_layout.addWidget(self.dir_button)
        left_layout.addLayout(dir_layout)
        
        # Parameters group
        params_group = QGroupBox("Parameters")
        params_layout = QGridLayout()
        
        params_layout.addWidget(QLabel("Number of simulations:"), 0, 0)
        self.sims_edit = QLineEdit("1")
        params_layout.addWidget(self.sims_edit, 0, 1)
        
        params_layout.addWidget(QLabel("Number of ants:"), 1, 0)
        self.ants_edit = QLineEdit()
        params_layout.addWidget(self.ants_edit, 1, 1)
        
        params_layout.addWidget(QLabel("Number of foragers:"), 2, 0)
        self.foragers_edit = QLineEdit()
        params_layout.addWidget(self.foragers_edit, 2, 1)
        
        params_layout.addWidget(QLabel("Distance (food source):"), 3, 0)
        self.distance_edit = QLineEdit()
        params_layout.addWidget(self.distance_edit, 3, 1)
        
        params_layout.addWidget(QLabel("Simulation time (s):"), 4, 0)
        self.time_edit = QLineEdit()
        params_layout.addWidget(self.time_edit, 4, 1)
        
        params_group.setLayout(params_layout)
        left_layout.addWidget(params_group)
        
        # Sugar/Viscosity group
        sv_group = QGroupBox("Sugar (0-1) or Viscosity in mPa (0-0.054)")
        sv_layout = QVBoxLayout()
        
        sv_layout.addWidget(QLabel("Be aware that results may differ when using sugar or viscosity"))
        
        self.sugar_radio = QRadioButton("Sugar")
        self.viscosity_radio = QRadioButton("Viscosity")
        self.sugar_radio.setChecked(True)
        
        radio_layout = QHBoxLayout()
        radio_layout.addWidget(self.sugar_radio)
        radio_layout.addWidget(self.viscosity_radio)
        sv_layout.addLayout(radio_layout)
        
        value_layout = QHBoxLayout()
        value_layout.addWidget(QLabel("Value:"))
        self.value_edit = QLineEdit()
        value_layout.addWidget(self.value_edit)
        sv_layout.addLayout(value_layout)
        
        sv_group.setLayout(sv_layout)
        left_layout.addWidget(sv_group)
        
        # Terrain
        terrain_layout = QHBoxLayout()
        terrain_layout.addWidget(QLabel("Terrain difficulty (0-1):"))
        self.terrain_edit = QLineEdit()
        terrain_layout.addWidget(self.terrain_edit)
        left_layout.addLayout(terrain_layout)
        
        # Behavior dropdown
        behav_layout = QHBoxLayout()
        behav_layout.addWidget(QLabel("Select an option:"))
        self.behav_combo = QComboBox()
        self.behav_combo.addItems(['Trophallaxis', 'Social Bucket', 'Both'])
        behav_layout.addWidget(self.behav_combo)
        left_layout.addLayout(behav_layout)
        
        # Method dropdown
        method_layout = QHBoxLayout()
        method_layout.addWidget(QLabel("Select a method:"))
        self.method_combo = QComboBox()
        self.method_combo.addItems(['simple', 'complex'])
        method_layout.addWidget(self.method_combo)
        left_layout.addLayout(method_layout)
        
        # Buttons
        button_layout = QHBoxLayout()
        self.save_button = QPushButton("SAVE")
        self.save_button.clicked.connect(self.save_settings)
        self.run_button = QPushButton("RUN")
        self.run_button.clicked.connect(self.run_simulation)
        button_layout.addWidget(self.save_button)
        button_layout.addWidget(self.run_button)
        left_layout.addLayout(button_layout)
        
        # Progress bar
        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 100)
        left_layout.addWidget(self.progress_bar)
        
        # Add stretch to push everything up
        left_layout.addStretch()
        
        # Right panel - Plot and warnings
        right_panel = QWidget()
        right_layout = QVBoxLayout(right_panel)
        
        # Warning label
        self.warning_label = QLabel("")
        self.warning_label.setWordWrap(True)
        self.warning_label.setMinimumHeight(50)
        right_layout.addWidget(self.warning_label)
        
        # Plot canvas
        self.plot_widget = QWidget()
        self.plot_layout = QVBoxLayout(self.plot_widget)
        right_layout.addWidget(self.plot_widget)
        
        # Add panels to main layout
        main_layout.addWidget(left_panel)
        main_layout.addWidget(right_panel, 1)  # 1 = stretch factor
    
    def browse_folder(self):
        """Open directory browser dialog"""
        folder = QFileDialog.getExistingDirectory(self, "Select Working Directory")
        if folder:
            self.dir_edit.setText(folder)
    
    def load_settings(self):
        """Load saved settings"""
        self.dir_edit.setText(self.settings.value("folder", ""))
        self.sims_edit.setText(self.settings.value("sims", "1"))
        self.ants_edit.setText(self.settings.value("ants", ""))
        self.foragers_edit.setText(self.settings.value("foragers", ""))
        self.distance_edit.setText(self.settings.value("distance", ""))
        self.time_edit.setText(self.settings.value("time", ""))
        self.value_edit.setText(self.settings.value("value", ""))
        self.terrain_edit.setText(self.settings.value("terrain", ""))
        
        use_sugar = self.settings.value("use_sugar", "true")
        if use_sugar == "true":
            self.sugar_radio.setChecked(True)
        else:
            self.viscosity_radio.setChecked(True)
        
        behav_index = int(self.settings.value("behavior", "0"))
        self.behav_combo.setCurrentIndex(behav_index)
        
        method_index = int(self.settings.value("method", "0"))
        self.method_combo.setCurrentIndex(method_index)
    
    def save_settings(self):
        """Save current settings"""
        self.settings.setValue("folder", self.dir_edit.text())
        self.settings.setValue("sims", self.sims_edit.text())
        self.settings.setValue("ants", self.ants_edit.text())
        self.settings.setValue("foragers", self.foragers_edit.text())
        self.settings.setValue("distance", self.distance_edit.text())
        self.settings.setValue("time", self.time_edit.text())
        self.settings.setValue("value", self.value_edit.text())
        self.settings.setValue("terrain", self.terrain_edit.text())
        self.settings.setValue("use_sugar", "true" if self.sugar_radio.isChecked() else "false")
        self.settings.setValue("behavior", str(self.behav_combo.currentIndex()))
        self.settings.setValue("method", str(self.method_combo.currentIndex()))
        
        self.progress_bar.setValue(0)
        self.warning_label.setText("Parameters saved!")
    
    def validate_inputs(self):
        """Validate all input fields"""
        fields = [
            self.sims_edit.text(),
            self.ants_edit.text(),
            self.foragers_edit.text(),
            self.distance_edit.text(),
            self.time_edit.text(),
            self.value_edit.text(),
            self.terrain_edit.text()
        ]
        
        if "" in fields:
            self.warning_label.setText("Please fill in all parameters")
            return False
        
        try:
            int(self.sims_edit.text())
            int(self.ants_edit.text())
            int(self.foragers_edit.text())
            int(self.distance_edit.text())
            int(self.time_edit.text())
            float(self.value_edit.text())
            float(self.terrain_edit.text())
        except ValueError:
            self.warning_label.setText("Invalid number format")
            return False
            
        return True
    
    def run_simulation(self):
        """Start the simulation in a separate thread"""
        if not self.validate_inputs():
            return
        
        self.warning_label.setText("Running...")
        self.progress_bar.setRange(0, 100)  # ← CHANGE THIS FROM 0-2 TO 0-100
        self.progress_bar.setValue(0)
        self.run_button.setEnabled(False)
        self.save_button.setEnabled(False)
        
        # Map behavior option to model values
        behav_map = {
            0: 1,  # Trophallaxis
            1: 0,  # Social Bucket
            2: 2   # Both
        }
        
        # Prepare parameters
        params = {
            'N': int(self.ants_edit.text()),
            'Nf': int(self.foragers_edit.text()),
            'D': int(self.distance_edit.text()),
            'time_sim': int(self.time_edit.text()),
            'value': float(self.value_edit.text()),
            'terrain': float(self.terrain_edit.text()),
            'behavior': behav_map[self.behav_combo.currentIndex()],
            'method_sb': self.method_combo.currentText(),
            'n_sims': int(self.sims_edit.text()),
            'use_sugar': self.sugar_radio.isChecked()
        }
        
        # Create and start simulation thread
        self.simulation_thread = SimulationThread(params)
        self.simulation_thread.finished.connect(self.on_simulation_finished)
        self.simulation_thread.progress.connect(self.update_progress)  # ← CONNECT THE SIGNAL
        self.simulation_thread.start()
    
    def update_progress(self, value):
        """Update the progress bar - this gets called when signal is emitted"""
        self.progress_bar.setValue(value)
    
    def on_simulation_finished(self, results, warning_message):
        """Handle simulation completion"""
        self.progress_bar.setValue(100)
        self.run_button.setEnabled(True)
        self.save_button.setEnabled(True)
        
        if results is None:
            self.warning_label.setText(warning_message)
            self.progress_bar.setValue(0)
            return
        
        self.warning_label.setText(f"{warning_message}\nSimulation finished!")
        
        # Save results to CSV
        folder = self.dir_edit.text()
        if folder:
            current_datetime = datetime.now()
            datetime_string = current_datetime.strftime("%Y%m%d_%H-%M-%S")
            results.to_csv(f'{folder}/{datetime_string}.csv')
        
        # Process results for plotting
        param1 = int(self.ants_edit.text())
        param5 = float(self.value_edit.text())
        
        results.fed = results.fed / param1
        grouped = results.groupby('time').mean().reset_index()
        
        # Calculate confidence interval
        ci = 1.96 * np.std(grouped.fed) / np.sqrt(len(grouped))
        
        # Create plot
        if self.sugar_radio.isChecked():
            plottitle = f'Sugar concentration = {param5}%'
        else:
            plottitle = f'Viscosity = {param5} mPA'
        
        # Clear previous plot
        self.clear_plot()
        
        # Create new canvas
        canvas = MatplotlibCanvas(self, width=5, height=4, dpi=100)
        canvas.axes.plot(grouped.time, grouped.fed, label="Fed Ants")
        canvas.axes.fill_between(grouped.time, 
                                 (grouped.fed - ci), 
                                 (grouped.fed + ci), 
                                 color='b', alpha=.1)
        canvas.axes.set_title(plottitle)
        canvas.axes.set_xlabel('Time')
        canvas.axes.set_ylabel('Proportion of fed ants')
        canvas.axes.set_ylim(0, None)
        canvas.axes.legend()
        canvas.draw()
        
        # Add to layout
        self.plot_layout.addWidget(canvas)
        self.figure_canvas = canvas
    
    def clear_plot(self):
        """Remove the current plot if it exists"""
        if self.figure_canvas is not None:
            self.figure_canvas.deleteLater()
            self.figure_canvas = None

def main():
    app = QApplication(sys.argv)
    
    # Set application information for settings
    app.setOrganizationName("AntVenture")
    app.setApplicationName("Simulation")
    
    window = AntVentureGUI()
    window.show()
    
    sys.exit(app.exec())

if __name__ == '__main__':
    main()
