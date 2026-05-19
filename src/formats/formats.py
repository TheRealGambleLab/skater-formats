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
class GeneData:
	gene: str # gene name
	chrom: str # chromosome
	strand: str # strand
	tss: int # genomic coordinate of TSS
	introns: dict[tuple[int,int],tuple[np.ndarray,np.ndarray]]|list[dict[tuple[int,int],tuple[np.ndarray,np.ndarray]]] # dictionary of TSS-normalized intron coordinates to (read_end_position, splice status)
	cps: np.ndarray # normalized coordinate of CPS
	pro: np.ndarray # normalized PROseq coverage
	tt: np.ndarray|list[np.ndarray] # normalized TTseq coverage
	mask: np.ndarray # normalized values for masking tt coverage regions

@dataclass
class SkaterData:
	gene:str # gene name
	chrom:str # chromosome
	strand:str # strand (+ or -)
	tss:int # genomic coordinate of TSS
	introns:dict[tuple[int,int],list[tuple[np.ndarray,np.ndarray]]] # dictionary of TSS-normalized intron coordinates to list[(read_end_position, splicing_status)*timepoint number]
	cps:np.ndarray # normalized coordinate of CPS
	cov:np.ndarray # numpy table of coverage for each timepoint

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
	scores:float|np.ndarray # Best RSS found during optimization
	status:str # Status of population at time of optimization
	parameters:np.ndarray # Parameters of best member of population
	emperics:np.ndarray=np.array([]) # Emperic parameters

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
	contamination:tuple[float,float] = (10**-5,10**4)