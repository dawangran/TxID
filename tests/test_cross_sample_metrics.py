import csv
import json
from pathlib import Path

import inspect
import tempfile
import unittest

from benchmarks.cross_sample_metrics import Observation, evaluate, keys, matrix_data, pair_scores
from benchmarks.independent_identity import IndependentTranscript, sha256_file

FP = "sha256:" + "a"*64


def obs(sample, caller, name, exons=((10,20),(30,40)), aliases=(), strand="+"):
    model = IndependentTranscript(name,"g","chr22",strand,exons)
    ids=model.identity(FP)
    return Observation(sample,caller,model,frozenset(aliases),ids["form"]["public_id"],
                       ids["splice_chain"]["public_id"] if ids["splice_chain"] else "")


def test_raw_name_reuse_can_merge_and_split_real_structure():
    a=[obs("s1","iq","local1"),obs("s1","iq","old",((50,60),))]
    b=[obs("s2","iq","different"),obs("s2","iq","local1",((70,80),))]
    raw=pair_scores(a,b,"raw_name")
    assert (raw["equal_coordinate_pairs"],raw["joined_pairs"],raw["false_merge_pairs"],raw["false_split_pairs"]) == (1,1,1,1)
    exact=pair_scores(a,b,"txid")
    assert exact["correctly_joined_pairs"]==1
    assert exact["false_merge_pairs"]==exact["false_split_pairs"]==0
    assert matrix_data(a+b,["s1","s2"],"qualified_name")[3]["columns"]==4
    assert matrix_data(a+b,["s1","s2"],"txid")[3]["columns"]==3


def test_duplicate_aliases_do_not_multiply_record_pairs():
    a=[obs("s1","iq",name,aliases=("ref1","ref2")) for name in ("a","b")]
    b=[obs("s2","iq","c",aliases=("ref1","ref2"))]
    result=pair_scores(a,b,"any_reference_alias")
    assert result["equal_coordinate_pairs"]==result["joined_pairs"]==result["correctly_joined_pairs"]==2
    assert matrix_data(a+b,["s1","s2"],"txid")[3]["occupied_cells"]==2


def test_alias_set_matrix_differs_from_any_alias_relation_without_transitivity():
    a=obs("s1","iq","a",aliases=("r1","r2"))
    b=obs("s2","iq","b",aliases=("r2",))
    assert pair_scores([a],[b],"reference_alias_set")["joined_pairs"]==0
    assert pair_scores([a],[b],"any_reference_alias")["joined_pairs"]==1
    c=obs("s2","st","c",((50,60),),aliases=("r1",))
    assert pair_scores([a],[c],"any_reference_alias")["false_merge_pairs"]==1


def test_missing_aliases_use_separate_fallback_keys_and_zero_denominators():
    a,b=obs("s1","iq","a"),obs("s2","iq","b")
    assert keys(a,"reference_alias_set")!=keys(b,"reference_alias_set")
    result=pair_scores([a],[b],"any_reference_alias")
    assert result["false_merge_rate"] is None
    assert result["false_split_rate"]==1
    empty=pair_scores([],[],"txid")
    assert empty["false_merge_rate"] is empty["false_split_rate"] is None


def test_end_variant_shared_chain_separate_form_opposite_strand_and_single_exon():
    a=obs("s1","iq","a")
    b=obs("s2","iq","b",((9,20),(30,41)))
    assert a.chain_id==b.chain_id and a.form_id!=b.form_id
    assert pair_scores([a],[b],"txid","chain")["correctly_joined_pairs"]==1
    assert pair_scores([a],[b],"txid","form")["joined_pairs"]==0
    assert a.form_id!=obs("s2","st","c",strand="-").form_id
    single=obs("s2","st","s",((10,40),))
    assert single.chain_id==""
    with unittest.TestCase().assertRaisesRegex(ValueError, "empty structural key"):
        matrix_data([single],["s1","s2"],"txid","chain")
    with unittest.TestCase().assertRaisesRegex(ValueError, "single-exon"):
        pair_scores([single],[single],"txid","chain")


def test_empty_chain_layer_retains_all_four_sample_caller_rows():
    domain={(s,c) for s in ("s1","s2") for c in ("isoquant","stringtie")}
    rows,cols,sets,metric=matrix_data([], ["s1","s2"], "txid", "chain", row_kind="sample_caller",row_domain=domain)
    assert len(rows)==4 and cols==[] and len(sets)==4
    assert metric["rows"]==4 and metric["columns"]==0 and metric["sparsity"] is None


def make_case(tmp_path, shared=True):
    ref=tmp_path/"ref.gtf"
    ref.write_text('chr22\ttest\texon\t10\t20\t.\t+\t.\tgene_id "g"; transcript_id "ref1";\n'
                   'chr22\ttest\texon\t30\t40\t.\t+\t.\tgene_id "g"; transcript_id "ref1";\n')
    record=lambda p:dict(path=p.name,sha256=sha256_file(p))
    manifest=dict(assembly_fingerprint=FP,annotation=record(ref),inputs=[])
    for i,(sample,caller) in enumerate([(s,c) for s in ("s1","s2") for c in ("isoquant","stringtie")]):
        exons=((10,20),(30,40)) if shared or sample=="s1" else ((110,120),(130,140))
        o=obs(sample,caller,f"n{i}",exons)
        gtf=tmp_path/f"{sample}.{caller}.gtf"
        gtf.write_text(''.join(f'chr22\ttest\texon\t{a}\t{b}\t.\t+\t.\tgene_id "g"; transcript_id "{o.name}";\n' for a,b in exons))
        mapping=tmp_path/f"{sample}.{caller}.tsv"
        with mapping.open("w",newline="") as f:
            row=dict(original_transcript_id=o.name,txid_form=o.form_id,txid_sc=o.chain_id,sample=sample,tool=caller)
            w=csv.DictWriter(f,list(row),delimiter="\t",lineterminator="\n");w.writeheader();w.writerow(row)
        manifest["inputs"].append(dict(sample=sample,caller=caller,registry_sample=sample,gtf=record(gtf),mapping=record(mapping)))
    path=tmp_path/"manifest.json";path.write_text(json.dumps(manifest))
    return path


def test_full_replay_preserves_multiplicity_and_is_byte_deterministic(tmp_path):
    manifest=make_case(tmp_path)
    a=evaluate(manifest,tmp_path/"a")
    document=json.loads(manifest.read_text());document["inputs"].reverse();manifest.write_text(json.dumps(document))
    b=evaluate(manifest,tmp_path/"b")
    assert a==b
    pooled=next(r for r in a["pair_metrics"] if r["grouping"]=="union_of_callers" and r["policy"]=="txid" and r["layer"]=="form")
    assert pooled["equal_coordinate_pairs"]==4
    for path in (tmp_path/"a").glob("*.tsv"):
        assert path.read_bytes()==(tmp_path/"b"/path.name).read_bytes()
    with unittest.TestCase().assertRaisesRegex(ValueError, "overwrite"):
        evaluate(manifest,tmp_path/"a")


def test_zero_shared_structures_is_reported_without_error(tmp_path):
    manifest=make_case(tmp_path,shared=False)
    result=evaluate(manifest,tmp_path/"out")
    assert all(g["shared_distinct"]==0 for g in result["groups"])
    assert len((tmp_path/"out/shared_structures.tsv").read_text().splitlines())==1


def test_tampered_mapping_with_refreshed_file_checksum_still_fails(tmp_path):
    manifest=make_case(tmp_path); document=json.loads(manifest.read_text())
    record=document["inputs"][0]["mapping"];path=tmp_path/record["path"]
    text=path.read_text();path.write_text(text.replace("txid:TF1.","txid:SE1."))
    record["sha256"]=sha256_file(path);manifest.write_text(json.dumps(document))
    with unittest.TestCase().assertRaisesRegex(ValueError, "independent exact identity"):
        evaluate(manifest,tmp_path/"out")
    assert not (tmp_path/"out").exists()


def load_tests(loader, tests, pattern):
    suite=unittest.TestSuite()
    for name, function in sorted(globals().items()):
        if name.startswith("test_") and callable(function):
            def run(function=function):
                if "tmp_path" in inspect.signature(function).parameters:
                    with tempfile.TemporaryDirectory(prefix="txid-cross-metrics-") as directory:
                        function(Path(directory))
                else:
                    function()
            suite.addTest(unittest.FunctionTestCase(run,description=name))
    return suite


if __name__ == "__main__":
    unittest.main()
