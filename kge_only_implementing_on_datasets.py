import os
import shutil
import pandas as pd
import csv
from datetime import date
import random
import numpy as np
import torch
import multiprocessing
import json
import sys
from itertools import product
from scipy.stats import uniform
from sklearn.model_selection import RandomizedSearchCV, RepeatedStratifiedKFold
from sklearn.utils.class_weight import compute_sample_weight
from xgboost import XGBClassifier

from dicee.executer import Execute
from dicee import KGE
from dicee.config import Namespace

from pykeen.triples import TriplesFactory, get_mapped_triples
from pykeen.sampling import BernoulliNegativeSampler
from pykeen.utils import set_random_seed
# from lightning.pytorch import seed_everything
# import lightning as pl
from pytorch_lightning import seed_everything

today = date.today().strftime('%Y-%m-%d')
SEED = 42
random.seed(SEED)
np.random.seed(SEED)
torch.manual_seed(SEED)
if torch.cuda.is_available():
    torch.cuda.manual_seed_all(SEED)
# set_random_seed(SEED)
seed_everything(SEED)

# MODELS = ["ComplEx"] #, "TransE", "Pykeen_QuatE"]  
EMB_DIM = 100
EPOCHS = 100
LR = 0.1
BATCH_SIZE = 1024
NUM_NEGS_PER_POS = 1  
SPLIT_RATIOS = [0.6, 0.2, 0.2] 

DISEASE_ID_TO_NAME = {
    '143100': 'Huntington_disease',
    '104300': 'Alzheimer_disease_type_1',
    '168600': 'late-onset_Parkinson_disease'
}

MODEL_CONFIG = {
    "QuatE":   {"dicee_name": "Pykeen_QuatE", "fused_dim": 800},
    "ComplEx": {"dicee_name": "ComplEx",       "fused_dim": 200},
    "TransE":  {"dicee_name": "TransE",        "fused_dim": 200},
}

TARGET_RELATIONS = [
    'http://purl.obolibrary.org/obo/RO_0002408',
    'http://purl.obolibrary.org/obo/RO_0011002',
    'http://purl.obolibrary.org/obo/RO_0002406'
]
RDF_TYPE = 'http://www.w3.org/1999/02/22-rdf-syntax-ns#type'
DRUG_TYPE = 'http://identifiers.org/sio:SIO_010038'
target_relation_encoding = {
    'http://purl.obolibrary.org/obo/RO_0002408': 0,
    'http://purl.obolibrary.org/obo/RO_0011002': 1,
    'http://purl.obolibrary.org/obo/RO_0002406': 2,
}

def run_split(full_graph_path, genes_path, output_dir="./"):
    genes_of_interest = []
    print(os.getcwd())
    with open(genes_path, 'r') as cf:
        next(cf)
        genesreader = csv.reader(cf)
        for row in genesreader:
            genes_of_interest.append(row[0])
    # genes_of_interest_identifiers = [f'https://identifiers.org/{x}' for x in genes_of_interest]  # Fixed URI
    genes_of_interest_identifiers = [curie_to_train_uri(g) for g in genes_of_interest]

    graph_df = pd.read_csv(full_graph_path, header=None)
    graph_df.columns = ['head', 'relation', 'tail']
    graph_df = graph_df.replace(' ', '_', regex=True)

    new_graph_df = graph_df[(graph_df['relation'].isin(TARGET_RELATIONS)) & 
                            ~(graph_df['tail'].isin(genes_of_interest_identifiers))]
    classifier_df = new_graph_df.groupby('relation').sample(frac=0.4, random_state=SEED)

    kge_graph = graph_df.drop(classifier_df.index)

    assert kge_graph.shape[0] + classifier_df.shape[0] == graph_df.shape[0]
    assert ~kge_graph.index.isin(classifier_df.index).any()

    classifier_df = classifier_df.copy()
    classifier_df['y'] = classifier_df['relation'].map(target_relation_encoding)

    all_drugs_df = graph_df[(graph_df['relation'] == RDF_TYPE) & (graph_df['tail'] == DRUG_TYPE)]
    all_drugs_df = all_drugs_df[['head']]

    # Save
    all_drugs_df.to_csv(f"{output_dir}/all_drugs.csv", index=False)
    kge_graph.to_csv(f"{output_dir}/kge_train_test_triples.csv", index=False)
    classifier_df.to_csv(f"{output_dir}/classifier_train_test.csv", index=False)
    print(f"Split done: KGE {kge_graph.shape[0]} | Classifier {classifier_df.shape[0]} | Drugs {all_drugs_df.shape[0]}")

def prep_dicee_dir(kge_path, dicee_dir):
    os.makedirs(dicee_dir, exist_ok=True)
    kge_df = pd.read_csv(kge_path, skiprows=2).astype(str)  # h,r,t

    tf = TriplesFactory.from_labeled_triples(kge_df.values)
    training, testing, validation = tf.split(SPLIT_RATIOS, random_state=SEED)

    pos_df = pd.DataFrame(training.triples, columns=['head', 'relation', 'tail'])

    pd.DataFrame(validation.triples, columns=['h', 'r', 't']).to_csv(f"{dicee_dir}/valid.txt", sep=',', index=False, header=False)
    pd.DataFrame(testing.triples, columns=['h', 'r', 't']).to_csv(f"{dicee_dir}/test.txt", sep=',', index=False, header=False)

    mapped_training = get_mapped_triples(training)
    bern_sampler = BernoulliNegativeSampler(mapped_triples=mapped_training, num_negs_per_pos=NUM_NEGS_PER_POS)
    negative_batch, _ = bern_sampler.sample(mapped_training)
    negative_batch = negative_batch.view(-1, 3) 

    neg_triples = []
    for triple in negative_batch:
        h, r, t = triple[0].item(), triple[1].item(), triple[2].item()
        neg_triples.append([
            training.entity_id_to_label[h],
            training.relation_id_to_label[r],
            training.entity_id_to_label[t]
        ])
    neg_df = pd.DataFrame(neg_triples, columns=['head', 'relation', 'tail'])

    train_df = pd.concat([pos_df, neg_df], ignore_index=True)
    train_df.to_csv(f"{dicee_dir}/train.txt", sep=',', index=False, header=False)
    # neg_df.to_csv(f"{dicee_dir}/bernoulli_negatives_{NUM_NEGS_PER_POS}x.csv", index=False)
    print(f"Bernoulli verification done: {len(neg_df)} negs ({NUM_NEGS_PER_POS}x per pos) – added to the positive: {len(pos_df)} to create train.txt: {len(train_df)}")

def train_model(model_name, dicee_dir, output_tag):
    args = Namespace()
    args.dataset_dir = dicee_dir
    args.model = model_name
    args.embedding_dim = EMB_DIM
    args.num_epochs = EPOCHS
    args.lr = LR
    args.optim = "Adam"
    args.separator = ","
    args.batch_size = BATCH_SIZE
    args.scoring_technique = "NegSample"
    # args.callbacks = {"Perturb": {"level": "out", "ratio": 0.10, "method": "Hard"}}
    # args.eval_model = "test"
    args.path_to_store_single_run = f"{output_tag}_{model_name}" 

    if torch.cuda.is_available():
        args.trainer = "PL"
        args.gpus = 1
        args.accelerator = "gpu"
        args.num_core = multiprocessing.cpu_count() - 2
    else:
        args.trainer = "torchCPUTrainer"

    reports = Execute(args).start()
    kge = KGE(path=f"{output_tag}_{model_name}")

    mrr = reports["Test"]["MRR"]
    h10 = reports["Test"]["H@10"]
    print(f"{model_name}: MRR={mrr:.4f} | H@10={h10:.4f}")

    return {"model": model_name, "MRR": mrr, "H@10": h10, "path": f"{output_tag}_{model_name}"}

def fuse_embedding(drug_uri, gene_uri, kge, FUSE_EMD):
    d_idx = kge.entity_to_idx.get(drug_uri)
    g_idx = kge.entity_to_idx.get(gene_uri)
    # if d_idx is None or g_idx is None:
    #     return np.zeros(FUSE_EMD, dtype=np.float32)
    d_emb = kge.model.entity_embeddings.weight[d_idx].cpu().detach().numpy()
    g_emb = kge.model.entity_embeddings.weight[g_idx].cpu().detach().numpy()
    return np.concatenate([d_emb, g_emb])

def ml_prediction(train_df, predict_df, output_path):
    print('Training XGBoost (clean)...')
    emb_col = train_df['fused_embedding']
    X = pd.DataFrame.from_dict(dict(zip(emb_col.index, emb_col.values))).T.astype(float)
    y = train_df['class'].astype(int)

    parameters = {
        'min_child_weight': [2, 3, 5, 8, 13, 20, 30],
        'gamma': [0, 0.2, 0.5, 0.8, 1.2, 1.6, 2.5, 4, 6],
        'reg_alpha': [0, 0.5, 1, 3, 5, 10],
        'reg_lambda': [0, 0.5, 1, 3, 5, 10],
        'subsample': uniform(0.5, 0.5),
        'colsample_bytree': uniform(0.2, 0.8),
        'max_depth': [4, 6, 8, 10, 12, 14, 16],
        'n_estimators': [35, 45, 50, 70, 80, 90, 100],
        'learning_rate': uniform(0, 0.3),
    }

    xgb_model_hyp = XGBClassifier(objective='multi:softmax', eval_metric='mlogloss')
    rskf = RepeatedStratifiedKFold(n_splits=10, n_repeats=5, random_state=SEED)
    randomized_search = RandomizedSearchCV(
        xgb_model_hyp, param_distributions=parameters,
        scoring='f1_weighted', n_iter=20, n_jobs=-1,
        cv=rskf.split(X, y), error_score='raise', random_state=SEED
    )

    weight = compute_sample_weight('balanced', y)
    randomized_search.fit(X, y, sample_weight=weight)

    # print('Best params:', randomized_search.best_params_)
    # print('Best score:', randomized_search.best_score_)
    best_f1 = round(randomized_search.best_score_, 5)
    print('Best cross-validated F1 (weighted):', best_f1)
    print('Best params:', randomized_search.best_params_)

    # Save individual F1 score
    f1_txt_path = f"clean-only-test-consistent-batches-recording-xgboost_f1_{model_key}.txt"
    with open(f1_txt_path, 'w') as f:
        f.write(str(best_f1))
    print(f"F1 score saved to: {f1_txt_path}")

    # Append to shared CSV (for easy comparison across models)
    scores_csv = "clean-only-test-consistent-batches-recording-xgboost_scores.csv"
    row = pd.DataFrame([{
        "model": model_key,
        "f1_weighted_cv": best_f1,
        "date": today
    }])
    if not os.path.exists(scores_csv):
        row.to_csv(scores_csv, index=False)
    else:
        row.to_csv(scores_csv, mode='a', header=False, index=False)
    print(f"F1 score appended to: {scores_csv}")

    emb_col_pred = predict_df['fused_embedding']
    X_pred = pd.DataFrame.from_dict(dict(zip(emb_col_pred.index, emb_col_pred.values))).T.astype(float)

    predictions = randomized_search.predict(X_pred)
    predictions_prob = randomized_search.predict_proba(X_pred)

    interaction_predictions_df = pd.DataFrame({
        'drug': predict_df['drug'],
        'gene': predict_df['gene'],
        'predicted_interaction': predictions,
        'confidence': np.max(predictions_prob, axis=1)
    }).sort_values("confidence", ascending=False)

    interaction_predictions_df.to_csv(output_path, index=False)
    print(f"Predictions saved to: {output_path}")
    return interaction_predictions_df

def curie_to_train_uri(curie: str) -> str:
    """
    - HGNC → https://identifiers.org/HGNC:XXXX
    - MONDO → http://purl.obolibrary.org/obo/MONDO_XXXX
    """
    if not isinstance(curie, str) or ':' not in curie:
        return curie  # Fallback if not CURIE

    prefix, local = curie.split(':')
    prefix = prefix.lower()
    local = local.strip()

    if prefix == 'hgnc':
        return f'https://identifiers.org/HGNC:{local}'
    elif prefix == 'mondo':
        return f'http://purl.obolibrary.org/obo/MONDO_{local}'
    
if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise ValueError("Usage: python pipeline.py {model} {disease_id} {symptom_name}")
    model_key = sys.argv[1]
    disease_id = sys.argv[2]
    symptom_name = sys.argv[3].replace(' ', '_') 

    model_cfg = MODEL_CONFIG[model_key]
    disease_name = DISEASE_ID_TO_NAME.get(disease_id)
    if disease_name is None:
        raise ValueError(f"Unknown disease_id '{disease_id}' – add to DISEASE_ID_TO_NAME dict")
    disease_name = disease_name.replace(' ', '_')

    datasets_dir = "./datasets"
    full_graph_path = f"{datasets_dir}/{disease_name}-{symptom_name}.csv"
    genes_path = f"{datasets_dir}/genes_of_interest-{symptom_name}.csv"
    # full_graph_path = f"full_graph1.csv"
    # genes_path = f"genes_of_interest.csv"
    # disease_name = "Huntington_disease"
    # symptom_name = f"Anger"
    # disease_id = "143100"

    if not os.path.exists(full_graph_path) or not os.path.exists(genes_path):
        raise FileNotFoundError(f"Missing: {full_graph_path} or {genes_path}")

    output_folder = f"./clean_removed_space_runs/{disease_name}-{symptom_name}_{today}"
    os.makedirs(output_folder, exist_ok=True)
    shutil.copy(full_graph_path, f"{output_folder}/{os.path.basename(full_graph_path)}")
    shutil.copy(genes_path, f"{output_folder}/{os.path.basename(genes_path)}")
    print(f"Copied inputs to {output_folder}")
    os.chdir(output_folder)  # Work in run dir

    full_graph_local = f"./{os.path.basename(full_graph_path)}"
    genes_local = f"./{os.path.basename(genes_path)}"

    # dataset_dir = "./kge_dataset"          # train/valid/test.txt live here
    all_drugs_path = "./all_drugs.csv"
    classifier_path = "./classifier_train_test.csv"
    # genes_path = f"./genes_of_interest-{symptom_name}.csv"  # assuming we copied the matching one

    if not os.path.exists(classifier_path):
        run_split(full_graph_local, genes_local, output_dir="./")        
    else:
        print(f"Ignoring thte kge-classifier split since the directory already has it")

    dicee_dir = "kge_dataset"
    if not os.path.exists(dicee_dir):
        prep_dicee_dir("./kge_train_test_triples.csv", dicee_dir)
    else:
        print(f"Ignoring the kge_dataset creation of train-test-valid split since it is already exists")

    all_results = []
    output_tag = f"kge_clean_only_test_consistent_batches_percent_recording_{disease_id}_{symptom_name}_run_"  
    result = train_model(model_cfg["dicee_name"], dicee_dir, output_tag)
    all_results.append(result)

    pd.DataFrame(all_results).to_csv(f"kge_results_{disease_id}_{symptom_name}.csv", index=False)
    with open(f"kge_results_clean_only_test_consistent_batches_recording_{disease_id}_{symptom_name}.json", 'w') as f:
        json.dump(all_results, f, indent=2)
    print(f"Done: Results/models in {output_folder}.")

    output_name = f"{output_tag}_{model_cfg['dicee_name']}"

    kge = KGE(path=output_name)

    clf_df = pd.read_csv(classifier_path, header=None, skiprows=1)
    clf_df.columns = ["drug", "relation", "gene", "class"]
    clf_df['fused_embedding'] = clf_df.apply(
        lambda r: fuse_embedding(r['drug'], r['gene'], kge, model_cfg["fused_dim"]), axis=1
    )
    all_drugs = pd.read_csv(all_drugs_path)['head'].tolist()
    with open(os.path.basename(genes_path)) as f:
        next(f)
        genes_raw = [line.strip() for line in f if line.strip()]

    # Convert genes to training URI format
    genes_uri = [curie_to_train_uri(g) for g in genes_raw]


    predict_df = pd.DataFrame([
        {"drug": d, "gene": g, "fused_embedding": fuse_embedding(d, g, kge, model_cfg["fused_dim"])}
        for d, g in product(all_drugs, genes_uri)
    ])

    predictions_path = f"clean-only-test-consistent-batches-recording-predictions_{model_key}.csv"
    ml_prediction(clf_df, predict_df, predictions_path)

    print(f"\nDone for {model_key}!")
    print(f"Predictions saved: {os.getcwd()}/{predictions_path}")
    print("Run this script again with other models → same dataset, new predictions file")

    