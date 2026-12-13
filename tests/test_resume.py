import csv
import json
import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import extract

def node(x):
    return {'id':x,'name':x,'labels':['biolink:Gene'],'taxon':extract.HUMAN,'equivalents':[x]}

class CheckpointTests(unittest.TestCase):
    def test_failed_single_query_is_not_a_negative(self):
        with patch.object(extract,'post',side_effect=RuntimeError('service unavailable')):
            with self.assertRaisesRegex(RuntimeError,'service unavailable'):
                extract.blocked_candidates([('protein_protein','A','B')],{'A':['A'],'B':['B']},{},{'A':'A','B':'B'},{},120)

    def test_linked_alias_is_detected_after_failed_batch_splits(self):
        batch=[('protein_protein','A','B'),('protein_protein','C','D'),('protein_protein','E','F')]
        members={'A':['A','a1'],'B':['B','b1'],'C':['C'],'D':['D'],'E':['E'],'F':['F']}
        lookup={v:k for k,values in members.items() for v in values}
        def fake_post(query,timeout,tries=2):
            left,right=query
            if len(left)>3: raise RuntimeError('simulated timeout')
            return [{'a':'a1','b':'b1'}] if 'a1' in left and 'b1' in right else []
        with patch.object(extract,'absence_query',side_effect=lambda a,b:(a,b)),patch.object(extract,'post',side_effect=fake_post):
            self.assertEqual(extract.blocked_candidates(batch,members,{},lookup,{},120),{batch[0]})

    def test_resume_with_larger_batch_preserves_pairs_and_split(self):
        nodes={f'NCBIGene:{i}':node(f'NCBIGene:{i}') for i in range(1,5)}
        specs=[('NCBIGene:1','NCBIGene:2','biolink:Protein','biolink:directly_physically_interacts_with'),('NCBIGene:3','NCBIGene:4','biolink:Protein','biolink:directly_physically_interacts_with'),('NCBIGene:1','CHEBI:1','biolink:Drug','biolink:target_for'),('NCBIGene:2','CHEBI:2','biolink:Drug','biolink:target_for'),('NCBIGene:1','MONDO:1','biolink:Disease','biolink:causes'),('NCBIGene:2','MONDO:2','biolink:Disease','biolink:causes')]
        def fake_nodes(db,timeout):
            db.execute("INSERT OR REPLACE INTO state VALUES ('node_rejections','{}')"); db.commit(); return nodes
        def fake_edges(db,nodes,batch,timeout):
            for i,(a,b,cat,pred) in enumerate(specs):
                row={'edge_id':str(i),'protein_id':a,'partner_id':b,'partner_name':b,'partner_labels':[cat],
                     'partner_taxon':extract.HUMAN if cat=='biolink:Protein' else None,'partner_equivalents':[b],
                     'predicate':pred,'subject_id':a,'object_id':b,'properties':{}}
                db.execute('INSERT OR IGNORE INTO raw VALUES (?,?,?,?)',(str(i),a,b,json.dumps(row)))
            db.commit()
        with tempfile.TemporaryDirectory() as d, patch.object(extract,'fetch_metadata',return_value={'release':'test'}), \
             patch.object(extract,'load_nodes',side_effect=fake_nodes),patch.object(extract,'fetch_edges',side_effect=fake_edges):
            with patch('sys.argv',['extract.py','--out-dir',d,'--absence-batch-size','10']), \
                 patch.object(extract,'post',side_effect=[[],RuntimeError('interrupted')]):
                with self.assertRaisesRegex(RuntimeError,'interrupted'): extract.main()
            db=sqlite3.connect(Path(d)/'extraction_state.sqlite3')
            before=db.execute('SELECT kind,a,b,split FROM resume_negatives').fetchall(); db.close()
            with patch('sys.argv',['extract.py','--out-dir',d,'--absence-batch-size','100']),patch.object(extract,'post',return_value=[]): extract.main()
            db=sqlite3.connect(Path(d)/'extraction_state.sqlite3')
            after=db.execute('SELECT kind,a,b,split FROM resume_negatives').fetchall(); db.close()
            self.assertEqual(len(before),1); self.assertEqual(len(after),6); self.assertTrue(set(before).issubset(after))
            with open(Path(d)/'train.csv') as f: train=list(csv.DictReader(f))
            with open(Path(d)/'heldout.csv') as f: held=list(csv.DictReader(f))
            self.assertFalse({r['pair_id'] for r in train}&{r['pair_id'] for r in held})

if __name__=='__main__': unittest.main()
