

```python
import util
from forward import *
from util_genome import *
import collections, functools
import numpy as np
```

    [0.2  0.2  0.23 0.18 0.19]



```bash
%%bash
wget ftp://ftp.ensembl.org/pub/release-91/fasta/saccharomyces_cerevisiae/dna/Saccharomyces_cerevisiae.R64-1-1.dna.chromosome.III.fa.gz &> down.log
```


```bash
%%bash
ipython nbconvert --to markdown Q5.ipynb --output Q5.md
```

    [TerminalIPythonApp] WARNING | Subcommand `ipython nbconvert` is deprecated and will be removed in future versions.
    [TerminalIPythonApp] WARNING | You likely want to use `jupyter nbconvert` in the future
    usage: ipython [-h] [--nbformat NOTEBOOKEXPORTER.NBFORMAT_VERSION]
                   [--reveal-prefix SLIDESEXPORTER.REVEAL_URL_PREFIX]
                   [--writer NBCONVERTAPP.WRITER_CLASS]
                   [--output-dir FILESWRITER.BUILD_DIRECTORY]
                   [--log-level NBCONVERTAPP.LOG_LEVEL]
                   [--to NBCONVERTAPP.EXPORT_FORMAT]
                   [--template TEMPLATEEXPORTER.TEMPLATE_FILE]
                   [--output NBCONVERTAPP.OUTPUT_BASE]
                   [--post NBCONVERTAPP.POSTPROCESSOR_CLASS]
                   [--config NBCONVERTAPP.CONFIG_FILE] [--execute]
                   [--allow-errors] [--stdout] [--stdin] [--inplace] [--debug]
                   [-y] [--no-prompt] [--generate-config]
    ipython: error: ambiguous option: --out could match --output-dir, --output



```python
if __name__ == '__main__':
    seqs = read_fasta('Saccharomyces_cerevisiae.R64-1-1.dna.chromosome.III.fa')
    gr,chunks = to_chunks(seqs[0][1],100,100)
    CG_densi = [CG_density(x) for x in chunks]
```


```python
import matplotlib.pyplot as plt
%matplotlib inline
plt.figure(figsize = [14,10])
plt.subplot(211)
plt.plot(np.array(gr)/1000, CG_densi)
plt.xlabel('Genomic coordinate (Kbp)')
plt.ylabel('Windowed CG density (%)')

plt.title('Choice of binning scheme')
plt.subplot(212)
# plt.figure()
#which()
ct,edges,_ = plt.hist(CG_densi,bins = np.linspace(0,1,101),normed=1)
mids = (edges[:-1] + edges[1:])/2
egs = mids[np.where( ct == 0 )]
egs = egs[(egs > 0.3) & (egs < 0.6)]
scheme1 = egs.copy()
scheme2 = np.array([0.26] + egs[:-1].tolist() )
plt.vlines(scheme1, 0,10,'g',label = 'scheme1')
plt.vlines(scheme2 - 0.0005,0,7,'r',label = 'scheme2')
plt.ylabel('Normalised count')
plt.xlabel('CG density (%)')
plt.xlim(0,0.7)
plt.legend()
print 'Scheme 1:'
print "The border of bins are:", scheme1

print 'Scheme 2:'
print "The border of bins are:", scheme2
plt.savefig('Q5_fig1.pdf')
```

    Scheme 1:
    The border of bins are: [0.355 0.415 0.475 0.575]
    Scheme 2:
    The border of bins are: [0.26  0.355 0.415 0.475]



![png](Q5_files/Q5_4_1.png)



```python
coded_CG_densi = classify(CG_densi,**construct_LR(scheme1))
_ = plt.hist(coded_CG_densi,alpha = 0.3, bins = np.arange(-0.5,5.5,0.25),label = 'scheme1')
coded_CG_densi = classify(CG_densi,**construct_LR(scheme2))
_ = plt.hist(coded_CG_densi,alpha = 0.3,bins = np.arange(-0.5,5.5,0.25),label ='scheme2')
plt.legend()
plt.ylabel('Count of emission')
plt.xlabel('Emission index')
plt.savefig('Q5_fig2.pdf')
```




    <matplotlib.text.Text at 0x7fa5875a91d0>




![png](Q5_files/Q5_5_1.png)



```python
mdl = util.Var_hmm.read_model(fname = 'Q3.hmm',
           emission_list = [str(x) for x in range(1,6)])
print mdl

lst = []
print '\nScheme 1'
coded_CG_densi = classify(CG_densi,**construct_LR(scheme1))
mdl.emission_likelihood([coded_CG_densi],debug = 1)
lst.append(coded_CG_densi)

print '\nScheme 2'
coded_CG_densi = classify(CG_densi,**construct_LR(scheme2))
_ = mdl.emission_likelihood([coded_CG_densi],debug = 1)
lst.append(coded_CG_densi)

print >>open('Q3.echain','w'),util.mat2str(np.vstack(lst))
#mdl.unicode()
```

    --------
    Internal state space size:2 
    Emission state space size:5 
    
    Initial distribution of internal states is:
    [[0.5 0.5]]
    
    Transition matrix is:
    [[0.8 0.2]
     [0.1 0.9]]
    
    Emission matrix is:
    [[0.2 0.5 0.2 0.1 0. ]
     [0.  0.1 0.4 0.4 0.1]]
    --------
    
    Scheme 1
    [array([4, 4, 4, ..., 3, 3, 4])]
    (3166,)
    Log-likelihood: [-4618.32308088]
    
    Scheme 2
    [array([4, 4, 4, ..., 4, 4, 4])]
    (3166,)
    Log-likelihood: [-4389.99715996]

