from pathlib import Path
import subprocess,sys,json,shutil,tempfile
root=Path(__file__).resolve().parent
names=['crt_isometry','binary_nullity','discriminant_geometry','successive_minima','spectral_theta','grounding_atlas']
with tempfile.TemporaryDirectory() as work:
    dst=Path(work)
    shutil.copytree(root/'scripts',dst/'scripts')
    (dst/'data').mkdir()
    for name in names:
        subprocess.run([sys.executable,str(dst/'scripts'/(name+'.py'))],check=True,timeout=180)
        expected=json.loads((root/'data'/(name+'.json')).read_text(encoding='utf8'))
        actual=json.loads((dst/'data'/(name+'.json')).read_text(encoding='utf8'))
        if actual!=expected:
            raise AssertionError(name+' differs from archived data')
        print('PASS: '+name,flush=True)
print('All six research certificates reproduced.')
