"""
Topology of Flag Manifolds
"""
from itertools import islice
import sys, os, random

#from sage.all import *
from sage.parallel.decorate import parallel
from sage.rings.integer_ring import ZZ
from sage.symbolic.ring import var
from sage.combinat.root_system.cartan_type import CartanType
from sage.combinat.root_system.weyl_group import WeylGroup
from sage.combinat.root_system.dynkin_diagram import DynkinDiagram
from sage.combinat.partition import Partitions
from sage.combinat.combination import Combinations
from sage.categories.coxeter_groups import CoxeterGroups
from sage.homology.chain_complex import ChainComplex
from sage.matrix.constructor import matrix
from sage.misc.persist import dumps, load, loads, save

class FlagManifoldTopology:
    """
    Class for computing the Topology a flag manifold.
    """

    import time, os
    
    global CHUNK_SIZE 
    CHUNK_SIZE = 50

    os.environ["SAGE_NUM_THREADS"] = '8'

    def __init__(self, T='A4', theta=[], from_file=True, MP=True, verbose=False):
        """
        Initializes a FlagManifold object.

        Parameters:
        - T (str): Cartan type of the flag manifold (default: 'A4')
        - theta (list): List of parameters for the partial flag manifold (default: [])
        - from_file (bool): Whether to load data from file (default: True)
        - MP (bool): Use multiprocessing techinique (default: True)
        - verbose (bool): Whether to display verbose output (default: True)
        """
        self.C = CartanType(T)
        self.T = list(self.C)
        self.W = WeylGroup(self.C)
        self.theta = theta
        self.diagram = DynkinDiagram(self.C)
        self.verbose = verbose
        self.index_set_max = self.W.index_set()
        self.max_elem = self.W.long_element()
        self.max_len = self.max_elem.length()
        self.from_file = from_file
        self.MP = MP

        self.create_folders()

        self.d = {}
        self.create_boundary()

    def __str__(self):
        """
        Returns a string representation of the FlagManifold object.

        Returns:
        - str: String representation of the FlagManifold object
        """
        return f"Flag manifold of {self.T[0]}{self.T[1]}. \nDynkin Diagram\n{self.diagram}"

    def folder(self):
        """"
        Data folder name
        """
        return f'data/{self.T[0]}_{self.T[1]}'

    def file_elements(self,l):
        """"
        Elements file name
        """
        return f'{self.folder()}/len{l}'
    
    def file_parabolic(self,l):
        """"
        Parabolic file name
        """
        return f'{self.folder()}/par{l}'

    def file_boundary(self,l):
        """"
        Boundary file name
        """
        return f'{self.folder()}/b{l:02d}'

    def create_folders(self):
        """
        Create folder, if it doesn't exists
        """
        try:
            os.mkdir('data')
        except:
            pass

        try:
            os.mkdir(self.folder())
        except:
            pass            

    def list_elements_of_length(self, l):
        """
        Returns the list of elements of length l.

        Parameters:
        - l (int): Length of the elements

        Returns:
        - list: List of elements of length l
        """
        return loads(load(self.file_elements(l)))
    

    def parabolic_number_list(self, theta):
        """
        Compute the parabolic number of list theta.
        
        Parameters:
        - theta (list): list of elements theta

        Returns:
        - int: A integer whose binary representation (an ... a2 a1) satisfies:
                ai = 1 if i in theta
                ai = 0 if i not in theta
        """
        return sum([1<<(i-1) for i in theta])
    

    def parabolic_number_w(self, w):
        """
        Compute the parabolic number of w.
        
        Parameters:
        - w (WeylGroup element): a Weyl group element

        Returns:
        - int: A integer whose binary representation (an ... a2 a1) satisfies:
                ai = 1 if i in theta
                ai = 0 if i not in theta
        """
        return self.parabolic_number_list(self.max_parabolic_contained(w))


    def max_parabolic_contained(self, w):
        """
        Compute the maximal parabolic theta such w in quotient W^theta.
        
        Parameters:
        - w (WeylGroup element): a Weyl group element

        Returns:
        - list: List theta
        """
        return tuple(i for i in self.index_set_max if not w.has_right_descent(i))

    def in_parabolic(self, a, b):
        """
        Check if two sets are contained via their parabolic numbers
        
        Parameters:
        - a (int): parabolic number
        - b (int): parabolic number

        Returns:
        - bool: True if a is 'contained' in b
                False otherwise
        """
        return b & a == a

    def coeff_nonzero(self, v, i, NF_v):
        """
        Computes the boundary coefficient, in the case it is nonzero.
        
        Parameters:
        - v (list): List representing a reduced word
        - i (int): Index where v[i:] is in the Normal Form
        - NF_v (list): Normal form of v

        Returns:
        - int: Coefficient, either 2 or -2
        """
        coeff = i

        ## If v is not in normal form, then count the moves required
        if v[:i] != NF_v[:i]:
            
            for z in range(i):
                if v[z] != NF_v[z]:
                    break

            ## Given w = s_0...s_i.x, u = s_0...s_{i-1}.x such that x in normal form
            ## Counts the moves from v to its normal form
            x = self.W.from_reduced_word(v[i:])

            for j in range(i-1,z-1,-1): ## Walks from s_{i-1} to s_z

                ##Compute the normal form of x
                x = self.W.simple_reflection(v[j])*x
                NF_x = x.reduced_word()

                ## If the first value of x coincides to the normal form, then x is equals to its normal form
                if v[j] == NF_x[0]:
                    ## Go to the next s_j
                    continue

                ## Finds the position that s_j was moved to.
                for k in range(0,self.l-j-2):
                    if v[j+k+1] != NF_x[k]:
                        coeff += k
                        break
                else:
                    coeff += k+1

                ## Update v to its normal form
                v[j:] = NF_x

        #Get the sign: +2 if moves+1 is even and -2 otherwise
        if coeff & 1:
             return 2

        return -2
    
    
    def lower_cover_coefficients(self, w):
        """
        Computes the coefficients for the lower covers of a given Weyl group element.

        Parameters:
        - w (WeylGroup element): The Weyl group element for which lower covers coefficients are computed

        Yields:
        - tuple: A tuple containing the Weyl group element covered and its coefficient
        """
        NF_w = w.reduced_word()

        ## List of indexes
        I = list(range(self.l))    
        
        temp = {}
        
        ## Lower covers of w
        for (v,alpha) in w.bruhat_lower_covers_coroots():

            ## If height is odd then coefficient is zero.
            if alpha.height() & 1:
                yield (v, 0)
                continue

            ## Else, the coefficient is +2 or -2

            ## Compute the bundary l
            ## Find i such that v correponds to w with the i-th position deleted (Deletion lema)

            u = NF_w[:]

            for (a,i) in enumerate(I):
                
                y = u.pop(i)

                try:
                    x = temp[i]
                except:
                    x = self.W.from_reduced_word(u)
                    temp[i] = x
                
                if x != v:
                    ## This isn't the correct position and give the value back
                    u.insert(i, y)
                    
                else:
                    I.pop(a)

                    break

            yield (v, self.coeff_nonzero(u, i, v.reduced_word()))

    
    @parallel()
    def lower_cover_coefficientsMP(self, chunk):
        """
        Computes the coefficients for the lower covers of a chunk of Weyl group elements in parallel.

        Parameters:
        - chunk (list): List of Weyl group elements for which coefficients are computed

        Returns:
        - dict: Dictionary containing the Weyl group elements as keys and a their corresponding covers with coefficients as values
        """
        return {w: [v for v in self.lower_cover_coefficients(w)] for w in chunk}
    

    def elements_iter(self, data):
        """
        Iterator for Weyl group elements.

        Parameters:
        - data (list): List of Weyl group elements

        Yields:
        - WeylGroup element: A Weyl group element from the data
        """
        for w in data:
            yield w
            

    def elements_chunks(self, data, SIZE=CHUNK_SIZE):
        """
        Splits the given data into chunks of specified size and yields each chunk.

        Parameters:
        - data (list): List of Weyl group elements
        - SIZE (int): Size of each chunk (default is 50)

        Yields:
        - list: A chunk of Weyl group elements
        """
        
        it = self.elements_iter(data)
        for i in range(0, len(data), SIZE):
            yield [w for w in islice(it, SIZE)]
            
    
    def create_boundary(self):
        """
        Computes the boundary of the flag manifold for each dimension and stores the results.

        The boundary is computed using either multiprocessing or serial computation based on the 'MP' attribute.
        The results are saved to files and dictionaries for future use.

        Returns:
        - None
        """
        start = self.time.time()

        ## Set the start element as the maximal
        self.elements_l_minus_one = {self.max_elem: 0}
        parabolic_list = [0]
        self.m = 1

        save(dumps(parabolic_list), self.file_elements(f'{self.max_len}_par'))
        save(dumps(self.elements_l_minus_one), self.file_elements(self.max_len))
        
        load_error = False
        
        for l in range(self.max_len,0, -1):
            ## Check the boundary file
            partial_time = self.time.time()
            
            if self.from_file and not load_error:
                try:
                    self.d[l] = loads(load(self.file_boundary(l)))
                    if self.verbose:
                        self.print_status(f"--> Time to load boundary {l:02d}: {self.time.time()-partial_time:.2f}s{' '*100}")
                    continue
                except:
                    # File not computed previously
                    load_error = True
                    self.elements_l_minus_one = loads(load(self.file_elements(l)))
                    
                    
            #partial_time = self.time.time()

            self.elements_l = self.elements_l_minus_one
            self.elements_l_minus_one = {}
            self.m = len(self.elements_l)

            ## Boundary of dimention l
            self.d[l] = matrix(ZZ, self.m, 0, sparse=True)

            self.l = l
            
            parabolic_list = []

            #total = 0
            
            ## Multiprocessing or serial
            if self.MP:
                # Compute all data using multiprocessing
                count = 0
                for _ ,chunk in self.lower_cover_coefficientsMP(self.elements_chunks(self.elements_l)): 
                    if self.verbose:
                        count += len(chunk)
                        self.print_progress_bar(count, self.m, f"--> Computing boundary {self.l}")
                        
                    for w, r in chunk.items():                                
                        for v, c in r:
                            try:
                                self.d[l][self.elements_l[w], self.elements_l_minus_one[v]] = c
                            except:
                                q = len(self.elements_l_minus_one)
                                self.elements_l_minus_one[v] = q

                                self.d[l] = self.d[l].augment(matrix(ZZ, self.m, 1, sparse=True))
                                self.d[l][self.elements_l[w], q] = c
                                parabolic_list.append(self.parabolic_number_w(v))

            else:
                for w, p in self.elements_l.items():
                    for v, c in self.lower_cover_coefficients(w):
                        try:
                            self.d[l][p, self.elements_l_minus_one[v]] = c
                        except:
                            q = len(self.elements_l_minus_one)
                            self.elements_l_minus_one[v] = q
                            
                            self.d[l] = self.d[l].augment(matrix(ZZ, self.m, 1, sparse=True))
                            self.d[l][p, q] = c
                            parabolic_list.append(self.parabolic_number_w(v))

            save(dumps(self.elements_l_minus_one), self.file_elements(l-1))
            save(dumps(parabolic_list), self.file_elements(f'{l-1}_par'))
            save(dumps(self.d[l]),self.file_boundary(l))

            if self.verbose:
                self.print_status(f"--> Time to compute boundary {l:02d}: {self.time.time()-partial_time:.2f}s{' '*100}")
                partial_time = self.time.time()

        if self.verbose:
            self.print_status(f"--> Time to compute bondaries: {self.time.time()-start:.2f}s{' '*100}\n")

        return


    def get_theta_boundary(self, theta=None):
        """
        Retrieves the boundary for a given theta or the default theta of the flag manifold.

        Parameters:
        - theta (list, optional): List of parameters for the partial flag manifold (default is None, uses self.theta)

        Yields:
        - matrix: Boundary matrix for the given theta in each dimension
        """
        if theta is None:
            theta = self.theta

        parabolic_number = self.parabolic_number_list(theta)
        max_len = (self.max_elem.coset_representative(theta)).length()

        elements_l = {}
        indexes_l = [0]

        for l in range(1, max_len+1):
            ## Check if it is the maximal flag
            if parabolic_number == 0:
                yield self.d[l]

            else:
                indexes_l_minus_one = indexes_l

                elements_l = self.list_elements_of_length(f'{l}_par')
                indexes_l = []

                for i, p in enumerate(elements_l):
                    ## Check if w is element of the quotient W^Theta
                    if self.in_parabolic(parabolic_number, p):
                        indexes_l.append(i)

                yield self.d[l].matrix_from_rows_and_columns(indexes_l, indexes_l_minus_one)


    def betti(self, theta=None, degree=None, ring=ZZ):
        """
        Computes the Betti numbers of the flag manifold.

        Parameters:
        - degree (int): Degree of the Betti numbers to compute (default: None, computes all degrees)
        - ring (Ring): Base ring for the Betti numbers (default: ZZ, the integers)

        Returns:
        - dict: Dictionary representing the Betti numbers, with degrees as keys and values as Betti numbers
        """   
        return ChainComplex(self.get_theta_boundary(theta), check=False, degree=1).betti(deg = degree, base_ring=ring)
    

    def qfactorial(self, n, t):
        """
        Computes the q-factorial of a given integer n and variable t.

        Parameters:
        - n (int): Integer value for which q-factorial is computed
        - t (Symbol): Variable t used in the q-factorial computation

        Returns:
        - int: Computed q-factorial polynomial
        """
        q = 1
        p = 1
        
        for i in range(n-1):
            q += t**(i+1)
            p *= q

        return p

    def qmultinomial(self, n, m, t):
        """
        Computes the q-multinomial coefficient for given integers n, m, and variable t.

        Parameters:
        - n (int): Total integer value for the multinomial coefficient
        - m (list): List of integers representing the individual values in the multinomial coefficient
        - t (Symbol): Variable t used in the q-factorial computation

        Raises:
        - Exception: If the sum of m does not equal n

        Returns:
        - int: Computed q-multinomial coefficient polynomial
        """
        if sum(m) != n:
            raise Exception("Erro")

        p = self.qfactorial(n,t)

        for i in m:
            p = p/self.qfactorial(i,t)

        return p

    def poincare_nice(self, p):
        """
        Simplifies the given Poincaré polynomial into a more readable and compact form.

        This method takes a polynomial `p` and returns its simplified representation.

        Parameters:
        - p (polynomial): The Poincaré polynomial to be simplified.

        Returns:
        - string: A simplified representation of the Poincaré polynomial.
        """   
        t = var("t")
        
        if p == 1:
            return '1'

        i = int(p.degree(t))
        
        ## Find divisors of the form 1+t^odd
        if i%2 == 0:
            i -= 1

        r = 1
        s = ''

        while i>1:
            q = p/(1+t**i)
            if q.denominator() == 1:
                r *= (1+t**i)

                p = q.numerator()
            else:
                i -= 2

        s = str(r)
        
        if s == '1':
            s = ''
        elif s[0] != '(':
            s = f'({s})'
            
            
        ## Find qmultinomial divisors t^8
        k = int(p.degree(t)/8)+1

        for n in range(k,1,-1):
            for m in reversed(Partitions(n)):
                if m == [n]:
                    continue

                q = p/self.qmultinomial(n,m,t**8)
                if q.denominator() == 1:
                    r *= self.qmultinomial(n,m,t**8)
                    if s != '':
                        s += '*'

                    s += f'(({n},{m},t^8))'
                    p = q.numerator()

        ## Find qmultinomial divisors t^4
        k = int(p.degree(t)/4)+1

        for n in range(k,1,-1):
            for m in reversed(Partitions(n)):
                if m == [n]:
                    continue

                q = p/self.qmultinomial(n,m,t**4)
                if q.denominator() == 1:
                    r *= self.qmultinomial(n,m,t**4)
                    if s != '':
                        s += '*'

                    s += f'(({n},{m},t^4))'
                    p = q.numerator()
        
        r *= p


        if s != '' and p != 1:
            s += f'*({str(p)})'
        if s == '':
            s = str(p)
            
        return s
    
    def poincare(self, theta=None, nice=True):
        """
        Computes the Poincaré polynomial of the flag manifold.

        Parameters:
        - theta (list, optional): List of parameters for the partial flag manifold (default is None, uses self.theta)
        - nice (bool): Whether to return the polynomial in a nice form (default: True)

        Returns:
        - polynomial: Poincaré polynomial of the flag manifold
        """
        t = var("t")
        p = 0

        b = self.betti(theta)

        for i, a in b.items():
            p += a*t**i

        if nice:    
            return self.poincare_nice(p)
        
        return p

    @parallel
    def poincareMP(self, theta=None, nice=True):
        """
        Computes the Poincaré polynomial of the flag manifold using multiprocessing.

        Parameters:
        - theta (list, optional): List of parameters for the partial flag manifold (default is None, uses self.theta)
        - nice (bool): Whether to return the polynomial in a nice form (default: True)

        Returns:
        - str: Poincaré polynomial of the flag manifold
        """
        return self.poincare(theta, nice)

    def poincare_all_partial_flags(self, nice=True):
        """
        Computes and prints the Poincaré polynomials for all partial flag manifolds.

        This function prints the Poincaré polynomials for all possible combinations
        of parameters for partial flag manifolds. It uses multiprocessing if the
        attribute self.MP is True.
        
        Parameters:
        - nice (bool): Whether to return the polynomial in a nice form (default: True)

        Yields:
        - tuple: A tuple containing the theta parameters and their corresponding
                 Poincaré polynomial.
        """
        n = self.T[1]

        if not self.MP:
            for i in range(n):
                for theta in Combinations(range(1,n+1),i):
                    if self.verbose:
                        self.print_status(f'--> Poincaré polynomial of {theta} computed.')
                        
                    yield (theta, self.poincare(theta, nice))

        else:
            x = []
            l = list(Combinations(range(1,n+1)))[:-1]
            random.shuffle(l)
            
            for k in self.poincareMP(list(zip(l, [nice]*len(l)))):
                if self.verbose:
                    self.print_status(f'--> Poincaré of {k[0][0][0]} computed.{" "*20}')
                        
                x.append(k)
            
            if self.verbose:
                self.print_status(f'--> All Poincaré polynomials computed.')
                print()
                
            ## Sort the result
            for i in range(n):
                for theta in Combinations(range(1,n+1),i):
                    for k,j in enumerate(x):
                        if theta == j[0][0][0]:
                            yield (theta, j[1])
                            x.pop(k)


    def print_progress_bar(self, index, total, label):
        """
        Prints a progress bar.

        Parameters:
        - index (int): Current index of the progress
        - total (int): Total number of iterations
        - label (str): Label for the progress bar
        """

        progress = index / total
        sys.stdout.write('\r')
        sys.stdout.write(f"{label}  [{'=' * int(50 * progress):{50}s}] {int(100 * progress)}% - {index}/{total}")
        sys.stdout.flush()

    def print_status(self, status):
        """
        Prints a status message.

        Parameters:
        - status (str): Status message
        """

        sys.stdout.write('\r')
        sys.stdout.write(status)
        sys.stdout.flush()