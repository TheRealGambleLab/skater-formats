import numpy as np
from copy import deepcopy

def overlap(intervals:list[tuple[int,int]]) -> dict[tuple[int,int],list[tuple[int,int]]]:
	"""overlap sorts a list of introns into windows containing overlapping introns.
	inputs:
	intervals - list of introns (start, stop)

	outputs:
	segments - dictionary where key is (window start, window stop) for overlapping introns
		and the value is a list of introns within that window. No windows can overlap.
	"""
	localInt = deepcopy(intervals)
	localInt.sort(key = lambda x: (x[0],-1*x[1]))
	segments = dict()
	while len(localInt) > 0:
		check = True
		bound = [localInt[0][0],localInt[0][1]]
		temp = [localInt.pop(0)]
		while check:
			check = False
			for i in localInt[:]:
				if bound[0] <= i[0] <= bound[1]:
					if i[1] > bound[1]:
						bound[1] = i[1]
					temp.append(i)
					localInt.remove(i)
					check = True
				elif bound[0] <= i[1] <= bound[1]:
					if i[0] < bound[0]:
						bound[0] = i[0]
					temp.append(i)
					localInt.remove(i)
					check = True
			temp.sort(key=lambda x: (x[1],x[0]))
		segments[(bound[0],bound[1])] = temp
	return segments

class Event:
	def __init__(self,txend,introns,start,stop,allcrit,base):
		self.start = start # normalized positions where event starts (included)
		self.stop = stop # normalized position where event ends (not-included)
		self.v = [0]+[i[1] for i in txend] + [i[2] for i in introns]
		self.v.sort() # Index of lambdas used in event
		self.basic = base # Type of the event (0 or 1 (base or not))

		# Find critical points
		five = [*set([i[0] for i in introns])]
		five.sort()
		three = [*set(i[1] for i in introns)]
		three.sort()
		cleave = [*set(i[0] for i in txend)]
		cleave.sort()
		self.critPoint = []
		for (i,j) in zip(five,range(len(five))):
			self.critPoint.append( (i,'F',j) )
		for (i,j) in zip(three,range(len(three))):
			self.critPoint.append( (i,'T',j) )
		for (i,j) in zip(cleave,range(len(cleave))):
			self.critPoint.append( (i,'C',j) )
		self.critPoint.sort() # [(normalized position, type ('F,T,C'), number)]

		# Write event code
		self.code = ''
		for i in self.critPoint:
			self.code += i[1] + str(i[2])
		# Add junctions to eventCode
		junction = []
		for i in introns:
			temp = [-1,-1]
			for j in self.critPoint: #critPoint is still sorted list
				if i[0] == j[0] and j[1] == 'F': # critpoint is intron start
					temp[0] = j[2]
				elif i[1] == j[0] and j[1] == 'T': # critpoint is intron end
					temp[1] = j[2]
			if temp[0] < 0 or temp[1] < 0: raise TypeError('Invalid Intron')
			junction.append(temp)
		junction.sort(key=lambda x: (x[1],x[0]))
		for j in junction:
			self.code += 'J'+str(j[0])+'_'+str(j[1])

		# Calculate used intervals
		self.usedIntervals = [] # ['F0','F0T0',...]
		self.int2jct = {} # {F0T0 : [F0,T0,J0_0]}
		self.jct2coord = {}
		for i in range(len(self.critPoint)):
			if not self.basic and self.critPoint[i][0] <= self.start:
				continue
			elif i == 0:
				self.usedIntervals.append(self.critPoint[i][1]+str(self.critPoint[i][2]))
				self.int2jct[self.usedIntervals[-1]] = []
				if self.critPoint[i][1] == 'C':
					self.int2jct[self.critPoint[i][1]+str(self.critPoint[i][2])] = [self.critPoint[i][1]+str(self.critPoint[i][2])]
					self.jct2coord[self.critPoint[i][1]+str(self.critPoint[i][2])] = (self.critPoint[i][0],'C')
			elif self.basic or self.critPoint[i][0] <= self.stop:
				self.usedIntervals.append(self.critPoint[i-1][1]+str(self.critPoint[i-1][2]) + self.critPoint[i][1]+str(self.critPoint[i][2]))
				self.int2jct[self.usedIntervals[-1]] = []
				if self.critPoint[i-1][1] == 'F':
					self.int2jct[self.usedIntervals[-1]].append(self.critPoint[i-1][1]+str(self.critPoint[i-1][2]))
					self.jct2coord[self.critPoint[i-1][1]+str(self.critPoint[i-1][2])] = (self.critPoint[i-1][0],'F')
				if self.critPoint[i][1] == 'T':
					self.int2jct[self.usedIntervals[-1]].append(self.critPoint[i][1]+str(self.critPoint[i][2]))
					self.jct2coord[self.critPoint[i][1]+str(self.critPoint[i][2])] = (self.critPoint[i][0],'T')
					for j in introns:
						if j[1] == self.critPoint[i][0]:
							x2 = str(self.critPoint[i][2]) # Get ending coord
							x1 = ''
							for k in self.critPoint: # Find 5' end
								if j[0] == k[0]:
									x1 = str(k[2])
									break
							self.int2jct[self.usedIntervals[-1]].append('J'+x1+'_'+x2)
							self.jct2coord['J'+x1+'_'+x2] = (j[0],j[1],'J')
				elif self.critPoint[i][1] == 'C':
					self.int2jct[self.usedIntervals[-1]].append(self.critPoint[i][1]+str(self.critPoint[i][2]))
					self.jct2coord[self.critPoint[i][1]+str(self.critPoint[i][2])] = (self.critPoint[i][0],'C')
			else:
				break

		
class Gene:
	""" Gene holds all required information for SKaTER to solve for coverage
	Functions:
	__init__ - initializes Gene
	defineEvents - uses introns and cleavage sites to idenfity event codes used
	getCoverage - parses BAM file to get coverage for each event
	showCoverage - generates a plot of coverage

	Parameters:
	name - Name of the gene (ex: ACTB)
	chr - chromosome
	strand - strand (+ or -)
	start - genomic coordinates for first ts start site
	stop - genomic coordinates for final tx stop site
	txend - normalized coordinates for CPS in gene
	intron - list of tuples describing introns (normalized start, normalized stop, lambda)
	events - list of Events
	model_name - name of parameter sets used to model coverage
	"""
	def __init__(self,refFlatGene,time=np.array([0,5,10,15,20,25,30,35,float('inf')]),allFromRefFlat=False,downstream=2000):
		### Initializes basic parameters for Gene ##
		# Write gene parameters from refFlatFile
		self.name = refFlatGene.gene
		self.chr = refFlatGene.chrom
		self.strand = refFlatGene.strand
		# NOTE: BED files are 0-based for 1st coord and 1-based for 2nd coord. 
		self.start = min(refFlatGene.txstart) # First nucleotide (+ strand direction (BED-based))
		self.stop = max(refFlatGene.txend) # First nucleotide not included in gene (+ strand direction(BED-based))
		self.bonus = downstream

		if self.strand == '+':
			self.txend = [ i-self.start for i in refFlatGene.txend] # TES (first nt past gene) (normalized to txstart at 0 in + direction)
		else:
			self.txend = [ self.stop-i for i in refFlatGene.txstart] # TES (first nt past gene) (normalized to txstart at 0 + direction)
		self.txend.sort()
		self.time = time

		if allFromRefFlat:
			temp = []
			for i in refFlatGene.introns:
				# Skip impossible introns
				if i[0] == i[1]: continue
				# i is a tuple of (first nt of intron, first nt of next exon)
				if self.strand == '+': x = [i[0] - self.start, i[1] - self.start]
				else: x = [self.stop - i[1], self.stop - i[0]]
				temp.append(x) # Add to list
			temp.sort(key=lambda x: (x[1],x[0])) # Sort list (order of introns matters)

			self.introns = []
			for i in range(len(temp)):
				self.introns.append((temp[i][0],temp[i][1],i+1)) #(start (first nt of intron), stop (first nt of next exon), V)
			self.defineEvents()

	def defineEvents(self):
		# Divide gene into event codes
		# Find all critical points
		five = [*set([i[0] for i in self.introns])]
		five.sort()
		three = [*set([i[1] for i in self.introns])]
		three.sort()
		cleave = [*set([i for i in self.txend])]
		cleave.sort()
		allCritTau = [0]+five+three+cleave
		allCritTau.sort()

		# Find intervals
		intervals = overlap(self.introns)

		# Find cleavage/splicing conflicts
		conflict_intervals = []
		for i in cleave:
			for j in intervals.keys():
				if j[0] <= i <= j[1]:
					conflict_intervals.append(j)
		conflict_introns = []
		for i in [*set(conflict_intervals)]:
			for j in intervals[i]:
				conflict_introns.append(j)
			del intervals[i]
		conflict_introns.sort(key=lambda x: (x[1],x[0]))

		# Find all intervals
		breakpoints = [0,abs(self.stop-self.start)+self.bonus]
		for i in self.txend:
			breakpoints.append(i)
		for i in intervals.keys():
			breakpoints.append(i[0])
			breakpoints.append(i[1])
		breakpoints = [*set(breakpoints)]
		breakpoints.sort()
		
		# Find events
		self.events:list[Event] = []
		c_with_v = [(cleave[i],i+len(self.introns)+1) for i in range(len(cleave))]
		basicBreak = [[],[]]
		for i in range(len(breakpoints)-1):
			temp = deepcopy(conflict_introns)
			if (breakpoints[i],breakpoints[i+1]) in intervals.keys():
				for j in intervals[(breakpoints[i],breakpoints[i+1])]:
					temp.append(j)
				self.events.append(Event(c_with_v,temp,breakpoints[i],breakpoints[i+1],allCritTau,False))
			else:
				basicBreak[0].append(breakpoints[i])
				basicBreak[1].append(breakpoints[i+1])
		self.events.append(Event(c_with_v,conflict_introns,basicBreak[0],basicBreak[1],allCritTau,True))

	def showEvents(self):
		for x in self.events:
			assert type(x) == Event
			print(x.basic,x.code,x.start,x.stop)
	
	def getCoverage(self,cov,jct,tss):
		# Takes in a tuple with annotated TSS, coverage for nucleotides past the TSS, and junction reads normalized to TSS and a list of TES 
		# Save coverage info
		self.cov = cov
		self.jct = jct

		# Find introns
		tempI = []
		tempC = []
		for x in self.jct:
			if x[-1] == 'J':
				tempI.append((x[0],x[1]))
			if x[-1] == 'C':
				tempC.append(x[0])
		tempI.sort(key=lambda x: (x[1],x[0]))
		tempC.sort()
		self.introns = []
		for i in range(len(tempI)):
			self.introns.append((tempI[i][0],tempI[i][1],i+1))
		self.txend = np.array(tempC)
		
		if self.strand == '+':
			self.start = tss
			self.stop = max(self.txend) + self.start
		else:
			self.stop = tss
			self.start = self.stop - max(self.txend)
		self.defineEvents()