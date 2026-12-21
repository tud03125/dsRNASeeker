"""Test syntax of the examples or check local sample inputs without invoking the workflow."""
import sys,os,shlex,re,tempfile,shutil
from pathlib import Path
if not __debug__: raise SystemExit('Run without -O')
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root))
from main import build_parser
from modules.workflow import _normalize_fastq_samplesheet
parser=build_parser()
def check(mode,p,real):
    with tempfile.TemporaryDirectory() as temp:
        data=_normalize_fastq_samplesheet(p,Path(temp))
    assert len(data) and data.sample_id.is_unique and data.sample_id.ne('').all()
    assert data.condition.ne('').all() and data.condition.nunique()>=2
    column={'fastq':'fastq_1','bam':'bam_path'}[mode]
    assert column in data and data[column].ne('').all(),column
    if real:
        for key in [column]+(['fastq_2'] if mode=='fastq' else []):
            for value in data[key]:
                if value and not (Path(value).is_file() and os.access(value,os.R_OK) and Path(value).stat().st_size):
                    raise SystemExit('Missing, empty or unreadable input for '+key+' in the sample sheet')
    print('PASS',mode,len(data),'rows',data.condition.nunique(),'conditions','readable paths' if real else 'example format')
    return data
if len(sys.argv)==1:
    for mode in ['fastq','fastq.single_end','bam']:
        d=check(mode.split('.')[0],root/('samplesheet.'+mode+'.example.tsv'),False)
        if mode=='fastq.single_end': assert d.fastq_2.eq('').all()
        if mode=='fastq': assert d.fastq_2.ne('').all()
    examples=re.findall(r'```bash\n(python3 main.py workflow [^\x60]+)\n```',(root/'README.md').read_text())
    seen=set()
    for command in examples[:2]:
        a=parser.parse_args(shlex.split(command.replace(chr(92)+chr(10),' '))[2:])
        seen.add(a.input_mode)
    assert seen=={'fastq','bam'}, seen
    print('PASS both README command lines parsed. Example files are templates. No reads processed.')
elif len(sys.argv)==3 and sys.argv[1] in ['fastq','bam']:
    check(sys.argv[1],sys.argv[2],True)
else: raise SystemExit('Use no arguments for templates or fastq|bam followed by a sample sheet')
