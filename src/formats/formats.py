import numpy as np

from dataclasses import dataclass

@dataclass
class GeneSimple:
	gene: str # gene name
	chrom: str # chromosome
	strand: str # strand
	upstream: int # genomic coordinate of nearest upstream gene
	txstart: np.ndarray # numpy array of gene start sites (genomic coordinate)
	introns: list[tuple[int,int]] # list of introns
	txend: np.ndarray # numpy array of gene end sites (genomic coordinate)
	downstream: int # genomic coordinate of nearest downstream gene

@dataclass
class GeneProp:
	gene:str # Gene name
	chrom:str # Chromosome name (chrN)
	strand:str # Strand (+ or -)
	tss:int # Genomic coordinate of TSS
	introns:list[tuple[int,int]] # Genomic coordinate of introns
	tes:list[int] # Genomic corodinate of TES
	downstream:int # Number of nucleotides downstream of final CPS to be included in optimization

@dataclass
class GeneData:
	gene: str # gene name
	chrom: str # chromosome
	strand: str # strand
	tss: int # genomic coordinate of TSS
	introns: dict[tuple[int,int],tuple[np.ndarray,np.ndarray]] # dictionary of TSS-normalized intron coordinates to (read_end_position, splice status)
	cps: np.ndarray # normalized coordinate of CPS
	pro: np.ndarray # normalized PROseq coverage
	tt: np.ndarray # normalized TTseq coverage

@dataclass
class OptimizerSolution:
	gene:str # gene name
	chrom:str # chromosome name (chrN)
	strand:str # strand (+ or -)
	tss:int # genomic coordinate of TSS
	tes:list[int] # Genomic coordinate of CPSs (will be upstream of TSS for negative strand genes)
	downstream:int # Number of nucleotides downstream of final CPS to be included in optimization
	introns:list[tuple[int,int]] # Genomic coordinates of introns
	seed:int # Seed used for optimization solution 
	gen:int # Number of generations of optimization
	scores:float # Best RSS found during optimization
	status:str # Status of population at time of optimization
	parameters:np.ndarray # Parameters of best member of population
	p_bounds:tuple[float,float]=None # Bounds for elongation rate multiplier

@dataclass
class OptimizerPopulation:
	seed:int # seed for optimizer
	generation:int # generation of optimizer
	scores:np.ndarray # rss scores for population
	parameters:np.ndarray # parameter population
	rng:np.random.Generator # random number generator

@dataclass
class Bounds:
	gs:tuple[float,float] = (10**-3,10**5)
	gb:tuple[float,float] = (10**-3,10**5)
	spawn:tuple[float,float] = (10**-8,10**2)
	drb:tuple[float,float] = (10**-4,10**4)
	splice:tuple[float,float] = (10**-5,10**3)
	cleave:tuple[float,float] = (10**-5,10**3)
	elongation:tuple[float,float] = (10.0,15000.0)
	alpha:tuple[float,float] = (0.31,1)
	contamination:tuple[float,float] = (10**-5,10**4)