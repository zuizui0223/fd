import unittest
import json
from global_portfolios import state_label
import numpy as np,pandas as pd
from global_portfolios import profile,pair_test,supported,morphology_states,columns,source_chunks,read_global
class TestPortfolios(unittest.TestCase):
    def test_local_family_conditioning(self):
        fam={"a":"f","b":"f","c":"g","d":"g"}
        st={"a":0,"b":1,"c":0,"d":1}
        r=profile({"a","c"},{"a","b","c","d"},fam,st,2)
        np.testing.assert_allclose(r,[.5,-.5])
    def test_family_is_not_trait_preference(self):
        fam={"a":"f","b":"f","c":"g","d":"g"}
        st={"a":0,"b":0,"c":1,"d":1}
        np.testing.assert_allclose(profile({"a","b"},set(fam),fam,st,2),[0,0])
    def test_too_few_host_species(self):
        self.assertFalse(supported({"a a","b b"}))
    def test_dataframe_shape_column_not_dataframe_dimensions(self):
        m=pd.DataFrame({"species":[f"g s{i}" for i in range(7)],
                        "tube":np.arange(7.),"shape":["bell"]*4+["tube"]*3,
                        "symmetry":["radial"]*7})
        q,cuts=morphology_states(m)
        self.assertEqual(len(q),7)
        self.assertEqual(q.state.iloc[0],(0,"bell","radial"))
        self.assertEqual(q.state.iloc[-1],(3,"tube","radial"))
    def test_observed_schema_database_and_doi(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as td:
            p=Path(td)/"source.csv"
            p.write_text("bee_species,plant_species,bee_family,x,y,interactionTypeName,database,referenceCitation,referenceDoi,sourceDOI\n")
            h,c=columns(p)
            self.assertEqual(c["source"],"database")
            self.assertEqual(c["reference_doi"],"referenceDoi")
    def test_cross_cell_pair_excludes_shared_plant_and_compares_receiver(self):
        rows=[];st={};fam={}
        shared="shared plant";st[shared]=1;fam[shared]="p"
        for cell,prefix in [(0,"a"),(4,"b")]:
            plants=[f"{prefix}{i} plant" for i in range(20)]
            for i,p in enumerate(plants):
                st[p]=int(i<10);fam[p]="p"
            for bee,f,host in [("same bee","apidae",plants[:5]+[shared]),
                               ("fill bee","halictidae",plants+[shared])]+(
                               [("other bee","apidae",plants[10:15]+[shared])] if cell==4 else []):
                for p in host:rows.append(dict(bee=bee,bee_family=f,plant=p,x500000=cell,y500000=0))
        result,records=pair_test(pd.DataFrame(rows),st,fam,500000)
        q=[x for x in records if x["bee"]=="same bee"][0]
        self.assertEqual(q["hosts1"],5)
        self.assertEqual(q["hosts2"],5)
        self.assertGreater(q["delta"],0)
        self.assertEqual(result["status"],"insufficient_support")
    def test_empty_scope(self):
        q=pd.DataFrame(columns=["bee","bee_family","plant","x500000","y500000"])
        r,rows=pair_test(q,{}, {},500000)
        self.assertEqual(r["n_receiver_species"],0)
        self.assertEqual(rows,[])
    def test_mixed_original_byte_csv_no_loss_and_native_join(self):
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from shapely.geometry import box
        from shapely.strtree import STRtree
        with TemporaryDirectory() as td:
            p=Path(td)/"source.csv"
            header=b"bee_species,plant_species,bee_family,x,y,interactionTypeName,database,referenceCitation,referenceDoi,sourceDOI\n"
            latin=b"Bombus terrestris,Trifolium pratense,Apidae,10,20,visitsFlowersOf,source,Auteur \xfa,10.1/a,10.1/b\n"
            utf=b"Bombus terrestris,Trifolium pratense,Apidae,10,20,visitsFlowersOf,source,Auteur \xc3\xba,10.1/c,10.1/b\n"
            p.write_bytes(header+latin+utf)
            _,c=columns(p)
            frame=next(source_chunks(p,c,5))
            self.assertEqual(frame.reference.iloc[0].encode("latin-1"),b"Auteur \xfa")
            self.assertEqual(frame.reference.iloc[1].encode("latin-1"),b"Auteur \xc3\xba")
            z,a=read_global(p,c,{"trifolium pratense"},STRtree([box(9,19,11,21)]),["TEST"],{"TEST":{"trifolium pratense"}},expected_rows=2)
            self.assertEqual(len(z),2)
            self.assertEqual(a["nonascii_original_byte_rows"],2)
            self.assertEqual(a["native_TDWG3_matched_rows"],2)
            self.assertTrue(z.direct.all())
            self.assertEqual(z.reference.nunique(),2)
    def test_serializable_native_numpy_trait_state(self):
        v=(np.int64(2),"bell","radial")
        self.assertEqual(json.loads(state_label(v)),[2,"bell","radial"])
if __name__=="__main__":unittest.main()
