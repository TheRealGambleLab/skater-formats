import numpy as np

from copy import deepcopy
from collections import defaultdict

from .formats import GeneData, SkaterData

def overlap(intervals:list[tuple[int,int,int]]) -> dict[tuple[int,int],list[tuple[int,int,int]]]:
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

def get_event_code(introns:list[tuple[int,int,int]],cps:list[tuple[int,int]]) -> str:
	# Find critical points
	five = list(set([i[0] for i in introns]))
	five.sort()
	three = list(set([i[1] for i in introns]))
	three.sort()
	cleave = list(set([i[0] for i in cps]))
	cleave.sort()
	temp = []
	for i,j in enumerate(five): temp.append((j,'F',i))
	for i,j in enumerate(three): temp.append((j,'T',i))
	for i,j in enumerate(cleave): temp.append((j,'C',i))
	temp.sort()

	# Add junctions to eventCode
	junction = []
	for i in introns:
		x = [-1,-1]
		for j in temp: #critPoint is still sorted list
			if i[0] == j[0] and j[1] == 'F': x[0] = j[2]# critpoint is intron start
			elif i[1] == j[0] and j[1] == 'T': x[1] = j[2]# critpoint is intron end
		if x[0] < 0 or x[1] < 0: raise TypeError('Invalid Intron')
		junction.append(x)
	junction.sort(key=lambda x: (x[1],x[0]))

	# Put together and return code
	return ''.join([f"{i[1]}{i[2]}" for i in temp]) + ''.join([f"J{j[0]}_{j[1]}" for j in junction])

def find_events(gene:GeneData|SkaterData) -> tuple[list[str],list[str]]:
	# Get introns
	if isinstance(gene,SkaterData):
		gene_introns = {i:(np.concatenate([y[0] for y in x]),np.concatenate([y[1] for y in x])) for i, x in gene.introns.items()}
	elif isinstance(gene.introns,(list,tuple)):
		temp:dict[tuple[int,int], tuple[list,list]] = defaultdict(lambda: ([], []))
		for x in gene.introns:
			for i, (a,b) in x.items():
				temp[i][0].append(a)
				temp[i][1].append(b)
		local_introns = dict(temp)
		gene_introns = {i:(np.concatenate(a),np.concatenate(b)) for i, (a,b) in local_introns.items()}
	else: gene_introns = gene.introns

	# Assign parameter for each intron and cps
	introns = list(gene_introns.keys())
	introns.sort(key=lambda x: (x[1],x[0]))
	introns_v = [(i[0],i[1],j) for j,i in enumerate(introns)]
	cps_v = [(c,j+len(introns_v)) for j,c in enumerate(gene.cps)]

	# Determine event intervals
	intervals = overlap(introns_v)

	# Get introns included in base event (i.e. those that conflict with cleavage)
	basic:list[tuple[int,int,int]] = []
	remove_intervals = []
	for i,k in intervals.items():
		if any([i[0] <= c <= i[1] for c in gene.cps]):
			basic.extend(k)
			remove_intervals.append(i)
	for i in remove_intervals:
		del intervals[i]
	
	required_events = list(set([get_event_code(x+basic,cps_v) for x in intervals.values()] + [get_event_code(basic,cps_v)]))

	# Determine which events are optional
	optional_events = []
	groups = [i for i in intervals.keys()]
	groups.sort()
	next_window = [groups[i+1][0] for i in range(len(groups[:-1]))]+[float('inf')]
	for intron,(pos,_) in gene_introns.items():
		pos_sorted = np.sort(pos)
		unassigned_positions = np.ones(len(pos_sorted),dtype=bool)
		local_introns = [i for i in basic]

		if intron in [(i[0],i[1]) for i in basic]:
			upcoming_window = min([g[0] for g in groups if g[0] > intron[1]], default=float('inf'))
			if np.any(np.logical_and(pos_sorted < upcoming_window, unassigned_positions)):
				local_introns = list(set(basic))
				local_introns.sort(key=lambda x: x[2])
				optional_events.append(get_event_code(local_introns,cps_v))
				unassigned_positions[pos_sorted < upcoming_window] = False

		for i,group in enumerate(groups):
			if intron[0] > group[1]:
				continue
			local_introns.extend(intervals[group])
			local_introns = list(set(local_introns))
			local_introns.sort(key=lambda x: x[2])
			idx = np.logical_and(pos_sorted < next_window[i], unassigned_positions)
			if not np.any(idx):
				continue
			optional_events.append(get_event_code(local_introns,cps_v))
			unassigned_positions[idx] = False
	optional_events = [i for i in set(optional_events) if i not in required_events]

	return required_events, optional_events
