import os, argparse
import numpy as np
import pandas as pd
import ast
from itertools import combinations
from scipy.spatial.distance import pdist
from scipy.stats import norm
from multiprocessing import Pool
from statsmodels.stats.multitest import multipletests
from sklearn.cluster import DBSCAN
from scipy.spatial import cKDTree


class SnapFISH_M:
    def __init__(self, coor_path, ann_path, path, suf, cores, cutoff, writeout=False, call_summit=False):
        self.path = path
        self.suf = suf
        self.id_col = "cell_id"
        self.pos_col = "pos"
        self.chr_col = "chr"

        self.data = pd.read_csv(coor_path, sep="\t")
        self.ann = pd.read_csv(ann_path, sep="\t")
        self.BINSIZE = self.ann["end"][0] - self.ann["start"][0]

        self.cores = cores
        self.cutoff = cutoff
        self.writeout = writeout
        self.call_summit = call_summit

        if not os.path.exists(path):
            os.mkdir(path)


    def run_SnapFISH_M(self):
        self.separate_by_chrs()


    def separate_by_chrs(self):
        # group the 3D coordinates and annotation file by chromosome
        # calculate 3D distances, conduct tests, and identify loop
        # candidates for each chromosome separately then return the
        # results
        for chr_num, sub_data in self.data.groupby(self.chr_col):
            sub_ann = self.ann[self.ann[self.chr_col]==chr_num]
            scp = SingleChrProcessor(
                data=sub_data.reset_index(drop=True),
                ann=sub_ann.reset_index(drop=True),
                suf=str(chr_num),
                sf=self,
                cores=self.cores,
                cutoff=self.cutoff,
                writeout=self.writeout,
                call_summit=self.call_summit
            )
            scp.single_chr_wrapper()


class SingleChrProcessor:
    def __init__(self, data, ann, cores, cutoff, suf, sf, writeout, call_summit=False):
        # add suffix so that files won't overwrite each other
        self.suf = sf.suf + "chr" + suf
        self.sf = sf
        # data and annotation file of a single chromosome
        self.data = data
        self.ann = ann
        self.BINSIZE = ann["end"][0] - ann["start"][0]
        self.bins = np.unique(ann["pos"]).tolist()
        self.combinations = list(combinations(self.bins, 3))
        self.cores = cores
        self.cutoff = cutoff
        self.writeout = writeout
        self.call_summit = call_summit


    def single_chr_wrapper(self):
        self.SnapFISH_M_step1() # generate 3D distance matrix
        self.SnapFISH_M_step2() # generate local background distance matrix
        self.SnapFISH_M_step3() # call triplets
        if self.call_summit:
            self.SnapFISH_M_step4() # call summits


    def insert_missing_rows(self):
        CELL_IDS = np.unique(self.data[self.sf.id_col])
        NUM_POS = self.ann.shape[0]

        cell_ids = np.repeat(CELL_IDS, NUM_POS)
        pos_ids = np.tile(self.ann[self.sf.pos_col], len(CELL_IDS))
        full_rids = set(zip(cell_ids, pos_ids))
        raw_rids = set(zip(self.data[self.sf.id_col], self.data[self.sf.pos_col]))
        # expected (cell id, locus id) - observed (cell id, locus id)
        missed_rows = full_rids - raw_rids

        if len(missed_rows) != 0:
            missed_rows = np.array(list(missed_rows))
            missed_df = pd.DataFrame(
                missed_rows,
                columns=[self.sf.id_col, self.sf.pos_col]
            )
            missed_df[self.sf.pos_col] = missed_df[self.sf.pos_col].astype("int")
            self.data = pd.concat([self.data, missed_df])

        # insert all missing cell id and locus id
        self.data = self.data.sort_values([self.sf.id_col, self.sf.pos_col])
        self.data = self.data.reset_index(drop=True)


    def SnapFISH_M_step1(self):
        self.insert_missing_rows()
        # calculate the pairwise distances within each cell
        dists = self.data.groupby(self.sf.id_col).apply(
            lambda x: pdist(x[["x", "y", "z"]].values)
        )
        dist_vals = np.array(dists.values.tolist())
        self.final = pd.DataFrame(
            dist_vals.T,
            columns=dists.index
        )

        # locus ID column, also 1D genomic locations since there
        # might be gaps between bins
        bins = np.array([*combinations(self.ann[["pos", "start"]].values, 2)])
        self.bin_cols = pd.DataFrame(
            bins.transpose(0, 2, 1).reshape((-1, 4)),
            columns=["bin1", "bin2", "end1", "end2"]
        )
        self.out_3D_dist = pd.concat([self.bin_cols, self.final], axis=1)
        if self.writeout:
            out_path = os.path.join(self.sf.path, f"output_3D_dist_{self.suf}.txt")
            self.out_3D_dist.round(4).to_csv(out_path, sep="\t", index=False)


    def SnapFISH_M_step2(self):
        CUT_LO = self.ann.loc[1, "start"] - self.ann.loc[0, "start"]
        CUT_UP = 2*CUT_LO
        print(CUT_LO)
        print(CUT_UP)

        # for 25/30Kb resolution, NUM_NBRS = 5^2-3^2=16
        # for  5Kb resolution, NUM_NBRS = 21^2-11^2 = 320
        # NUM_NBRS = ((CUT_UP-2)/self.BINSIZE*2 + 1)**2 - ((CUT_LO-1)/self.BINSIZE*2 + 1)**2
        NUM_NBRS = 16 if self.BINSIZE >= 20e3 else 320

        local_background = []

        for i in range(self.out_3D_dist.shape[0]):
            row_i = self.out_3D_dist.iloc[i, 4:]
            # calculate the 1D distances between the ith bin pair and all other bins
            end1_i = self.out_3D_dist["end1"][i]
            bin1_dist = abs(self.out_3D_dist["end1"] - end1_i)
            end2_i = self.out_3D_dist["end2"][i]
            bin2_dist = abs(self.out_3D_dist["end2"] - end2_i)

            # filter by 1D distances
            filter_up = (bin1_dist <= CUT_UP)&(bin2_dist <= CUT_UP)
            filter_lo = (bin1_dist <= CUT_LO)&(bin2_dist <= CUT_LO)
            filter_x = filter_up&(~filter_lo)
            x_bins = self.bin_cols[filter_x]
            x_mean = self.final[filter_x].mean()
            # skip if no enough background
            low_resol = self.BINSIZE >= 20e3 and len(x_bins) < NUM_NBRS/2
            high_resol = self.BINSIZE < 20e3 and len(x_bins) <= 2
            not_enough_nbr = low_resol or high_resol
            if len(x_mean) == 0 or len(row_i) == 0 or not_enough_nbr:
                mean_val = pd.Series(np.nan, index=self.final.columns)
            else:
                nan_count = self.final[filter_x].isna().sum()
                x_mean[nan_count > (len(x_bins)*2 / 3)] = np.nan
                mean_val = pd.Series(x_mean.values, index=self.final.columns)
            local_background.append(mean_val)

        local_background_df = pd.DataFrame(local_background)
        local_background_df.index = self.bin_cols.index
        self.out_local_background = pd.concat([self.bin_cols,local_background_df], axis=1)
        integer_cols = ["bin1","bin2","end1","end2"]
        self.out_local_background[integer_cols] = self.out_local_background[integer_cols].astype(int)
        if self.writeout:
            out_lb_path = os.path.join(self.sf.path, f"output_local_background_{self.suf}.txt")
            self.out_local_background.to_csv(out_lb_path, index=False, sep="\t")

    # create line index for pairwise combination
    def create_binpair_dict(self):
        binpair_dict = {}
        for idx, row in self.out_3D_dist.iterrows():
            binpair = (row['bin1'],row['bin2'])
            binpair_dict[binpair] = idx
        return binpair_dict

    # create line index for each threeway combination
    def create_threeway_dict(self):
        threeway_dict = {}
        for combo in self.combinations:
            index_triplet = (
                self.binpair_dict.get((combo[0], combo[1])),
                self.binpair_dict.get((combo[0], combo[2])),
                self.binpair_dict.get((combo[1], combo[2]))
            )
            threeway_dict[combo] = index_triplet
        return threeway_dict

    def calculate_cutoff(self):
        # define cutoff as the average distances of adjacents bins
        adjacent_df = self.out_3D_dist[self.out_3D_dist["bin2"] - self.out_3D_dist["bin1"] == 1]
        median = adjacent_df.iloc[:, 4:].median()
        cutoff_value = median.mean()
        return cutoff_value

    def process_combo(self, combo):
        indices = self.threeway_dict.get(combo)

        # calculate median of each bin pair
        rows = self.out_3D_dist.iloc[list(indices), 4:]
        meds = rows.median(axis=1)
        med1, med2, med3 = meds.iloc[0], meds.iloc[1], meds.iloc[2]

        # initialize numbers for each combination
        # n_total, n_NaN_lb, n_cases_lb, n_NaN_cutoff, n_cases_cutoff2, n_cases_cutoff3 = 0, 0, 0, 0, 0, 0
        n_total, n_NaN, n_cases = 0, 0, 0

        for cell_idx in range(4, len(self.out_3D_dist.columns)):
            n_total += 1

            vals_dist_list = [self.out_3D_dist.iloc[idx,cell_idx] for idx in indices]
            vals_local_list = [self.out_local_background.iloc[idx,cell_idx] for idx in indices]

            # compare with local background
            if any(pd.isna(val) for val in vals_dist_list + vals_local_list):
                n_NaN += 1
            else:
                if any(val_dist > val_local for val_dist,val_local in zip(vals_dist_list,vals_local_list)):
                    continue
                else:
                    n_cases += 1

        return n_total, n_total-n_NaN, n_cases, med1, med2, med3

    def calculate_gaps(self,combo):
        gaps = [j - i for i, j in zip(combo[:-1], combo[1:])]
        return '-'.join(map(str, gaps))

    def process_in_1Dgroup(self,group):
        vals = group["contact_frequency"].values
        n_trim = round(0.05 * len(vals))
        if n_trim > 0:
            sorted_vals = sorted(vals, reverse=True)
            remaining = sorted_vals[n_trim:]
        else:
            remaining = vals

        group["mean"] = np.mean(remaining)
        group["std"] = np.std(remaining)
        group["z-score"] = (group["contact_frequency"] - group["mean"]) / group["std"]
        group["p-value"] = norm.sf(group["z-score"])
        group["q-value"] = multipletests(group["p-value"], method="fdr_bh")[1]

        return group

    def SnapFISH_M_step3(self):
        self.binpair_dict = self.create_binpair_dict()
        self.threeway_dict = self.create_threeway_dict()

        if self.cutoff is None:
            self.cutoff = self.calculate_cutoff()

        print("The Euclidean distance cutoff on",self.suf, "is", round(self.cutoff,4))

        with Pool(processes=self.cores) as pool:
            results = pool.map(self.process_combo, self.combinations)

        total_col, nonNaN, cases_lb_col, a_b, a_c, b_c = zip(*results)

        self.result_df = pd.DataFrame({
            'combination': self.combinations,
            'total': total_col,
            'nonNaN': nonNaN,
            'cases': cases_lb_col,
            'a_b_median': a_b,
            'a_c_median': a_c,
            'b_c_median': b_c
        })

        self.result_df = self.result_df[self.result_df["nonNaN"] >= 0.05*self.result_df["total"]]
        self.result_df["contact_frequency"] = self.result_df["cases"]/self.result_df["nonNaN"]

        # adjust 1D distance
        self.result_df["gaps"] = self.result_df["combination"].apply(self.calculate_gaps)
        self.result_df = self.result_df.groupby("gaps").apply(self.process_in_1Dgroup)

        out_proportion_path = os.path.join(self.sf.path,f"output_proportion_{self.suf}.txt")
        out_cols = ["combination", "contact_frequency", "z-score", "p-value", "q-value"]
        self.result_df[out_cols].to_csv(out_proportion_path,sep="\t",index=False)

    def apply_cluster_triplets(self, x):
        """
        Helper function to summarize a cluster and select its summit.
        The summit is the triplet with the highest z-score.
        """
        x["ClusterSize"] = len(x)
        x["NegLog10FDR"] = sum(-np.log10(x["q-value"]))
        # Keep only the one with the most significant test statistic (highest z-score)
        return x.iloc[[np.argmin(x["q-value"])]]

    def SnapFISH_M_step4(self):
        print(f"Calling triplet summits for {self.suf}...")

        candidates = self.result_df[
            (self.result_df["q-value"] < 0.05) &
            (self.result_df["z-score"] > 0) &
            (self.result_df["gaps"] != "1-1")
        ].copy()

        if candidates.empty or len(candidates) < 2:
            print(f"Fewer than 2 significant candidates for {self.suf}, no clustering possible.")
            summit_path = os.path.join(self.sf.path, f"output_triplet_summit_{self.suf}.txt")
            pd.DataFrame().to_csv(summit_path, sep="\t", index=False)
            return

        ann_starts = self.ann.set_index('pos')['start']
        if isinstance(candidates['combination'].iloc[0], str):
            candidates['combination'] = candidates['combination'].apply(ast.literal_eval)
        candidates['s1'] = candidates['combination'].apply(lambda x: ann_starts.get(x[0]))
        candidates['s2'] = candidates['combination'].apply(lambda x: ann_starts.get(x[1]))
        candidates['s3'] = candidates['combination'].apply(lambda x: ann_starts.get(x[2]))

        GAP = self.ann.loc[1, "start"] - self.ann.loc[0, "start"]

        # use DBSCAN to label clusters
        coords = candidates[['s1', 's2', 's3']].values
        tree = cKDTree(coords)
        list_of_neighbors = tree.query_ball_tree(tree, r=GAP, p=np.inf)
        neighbor_counts = [len(neighbors) for neighbors in list_of_neighbors]
        adaptive_min_samples = max(3, int(np.percentile(neighbor_counts, 95)))
        # first find large dense clusters
        db_pass1 = DBSCAN(eps=GAP, min_samples=adaptive_min_samples, metric='chebyshev').fit(coords)
        candidates['label'] = db_pass1.labels_
        # second find small clusters from remaining noise
        noise_indices = candidates.index[candidates['label'] == -1]
        if len(noise_indices) > 1:
            noise_coords = candidates.loc[noise_indices, ['s1', 's2', 's3']].values
            db_pass2 = DBSCAN(eps=GAP, min_samples=2, metric='chebyshev').fit(noise_coords)
            max_pass1_label = candidates['label'].max()
            new_labels = [l + max_pass1_label + 1 if l != -1 else -1 for l in db_pass2.labels_]
            candidates.loc[noise_indices, 'label'] = new_labels

        clusters = candidates[candidates['label'] != -1].copy()
        if not clusters.empty:
            summits_clusters = clusters.groupby("label", group_keys=False).apply(self.apply_cluster_triplets)
        else:
            summits_clusters = pd.DataFrame()

        singleton = candidates[candidates['label'] == -1].copy()
        if not singleton.empty:
            singleton['ClusterSize'] = 1
            singleton['NegLog10FDR'] = -np.log10(singleton['q-value'])
        summits = pd.concat([summits_clusters, singleton], ignore_index=True)

        singleton_filter = (summits["contact_frequency"] >= 1/3) & (summits["ClusterSize"] == 1)
        cluster_filter = (summits["contact_frequency"] >= 0.25) & (summits["ClusterSize"] >= 2)

        final_summits = summits[singleton_filter | cluster_filter]
        out_cols = ["combination", "contact_frequency", "z-score", "p-value", "q-value", "ClusterSize"]
        final_summits = final_summits[out_cols].sort_values(by="q-value").reset_index(drop=True)

        summit_path = os.path.join(self.sf.path, f"output_triplet_summit_{self.suf}.txt")
        final_summits.to_csv(summit_path, index=False, sep="\t")


def create_parser():
    parser = argparse.ArgumentParser()
    parser.add_argument('--coordir', action = 'store', \
                        required = True, help = 'coor directory')
    parser.add_argument('--outdir', action = 'store', \
                        required = True, help = 'output directory')
    parser.add_argument('--anndir', action = 'store', \
                        required = True, help = 'file list directory')
    parser.add_argument('--dataname', action = 'store', \
                        required = True,  help = 'data name')
    parser.add_argument('--cores', action = 'store', type=int, \
                        required = True,  help = 'CPU cores')
    parser.add_argument('--cutoff', action = 'store', type=int, \
                        required = False,  help = 'Euclidean distance fixed threshold')
    parser.add_argument('--writeout', action = 'store_true', \
                        help = 'write out 3D distance and local background')
    parser.add_argument('--call_summit', action = 'store_true', \
                        help = 'call triplet summits after triplet calling')
    return parser.parse_args()


if __name__ == "__main__":
    args = create_parser()
    sf = SnapFISH_M(
        coor_path = args.coordir,
        ann_path = args.anndir,
        path = args.outdir,
        suf = args.dataname,
        cores = args.cores,
        cutoff = args.cutoff,
        writeout = args.writeout,
        call_summit = args.call_summit
    )
    sf.run_SnapFISH_M()
