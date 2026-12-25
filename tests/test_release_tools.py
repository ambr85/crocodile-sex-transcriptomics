"""Synthetic packaging tests; no study files or animal records."""
import importlib.util,json,tempfile,unittest,hashlib
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('materialize',ROOT/'tools/materialize.py')
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)

class PackagingTests(unittest.TestCase):
    def test_materialization_and_refusal_to_overwrite(self):
        with tempfile.TemporaryDirectory() as td:
            home=Path(td);repo=home/'repo';repo.mkdir();(repo/'source').mkdir();(repo/'provenance').mkdir()
            text='label="ANIMAL_001_TOKEN"\nroot="{{WORKSPACE_ROOT}}"\n'
            (repo/'source/example.py').write_text(text)
            record={'path':'source/example.py','target':'example.py','public_sha256':hashlib.sha256(text.encode()).hexdigest()}
            (repo/'provenance/source_manifest.json').write_text(json.dumps([record]))
            bindings=home/'bindings.json';bindings.write_text(json.dumps({'bindings':{'ANIMAL_001':'SYNTHETIC_SUBJECT'}}))
            old=module.REPO;module.REPO=repo
            try:
                work=home/'private';self.assertEqual(module.materialize(work,bindings),1)
                self.assertIn('SYNTHETIC_SUBJECT',(work/'example.py').read_text())
                self.assertEqual(module.materialize(work,bindings),1)
                (work/'example.py').write_text('changed')
                with self.assertRaises(ValueError):module.materialize(work,bindings)
                with self.assertRaises(ValueError):module.materialize(repo/'private',bindings)
            finally:module.REPO=old

    def test_missing_binding_creates_no_workspace(self):
        with tempfile.TemporaryDirectory() as td:
            home=Path(td);repo=home/'repo';(repo/'source').mkdir(parents=True);(repo/'provenance').mkdir()
            text='x="ANIMAL_001_TOKEN"';(repo/'source/x.R').write_text(text)
            (repo/'provenance/source_manifest.json').write_text(json.dumps([{'path':'source/x.R','target':'x.R','public_sha256':hashlib.sha256(text.encode()).hexdigest()}]))
            b=home/'b.json';b.write_text('{"bindings":{}}')
            old=module.REPO;module.REPO=repo
            try:
                with self.assertRaises(ValueError):module.materialize(home/'work',b)
                self.assertFalse((home/'work').exists())
            finally:module.REPO=old

if __name__=='__main__':unittest.main()
