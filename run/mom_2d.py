#############################################################
### METHOD OF MOMENTS (MOM)                               ###
### POINT MATCHING AND PIECEWISE CONSTANT BASIS FUNCTIONS ###
### by: OAMEED NOAKOASTEEN                                ###
#############################################################

import os
import numpy           as np
import scipy           as sp
import scipy.integrate as integrate

def rJSON(filename):
    import json
    with open(filename, 'r') as file:
        x = json.load(file)
    return x

def get_mesh(params):
    def get_mesh_1d_cylinder():
        nodes = np.linspace(0, 2*np.pi, num = params[0][0] + 1, endpoint = True)
        mesh  = [[nodes[i],nodes[i+1]] for i in range(params[0][0])]
        return nodes, mesh
    def get_mesh_1d_rod():
        nodes = np.linspace(0, 1, num = params[0][0] + 1, endpoint = True)
        mesh  = [[nodes[i],nodes[i+1]] for i in range(params[0][0])]
        return nodes,mesh
    def get_mesh_2d_plate():
        lx      = 1
        ly      = params[1]['ratio']*lx
        numdivx = params[0][0]
        delta   = 1/numdivx
        numdivy = int(np.floor(ly/delta))
        nodes   = [np.linspace(0, lx, num = numdivx + 1, endpoint = True),
                   np.linspace(0, ly, num = numdivy + 1, endpoint = True) ]
        mesh    = []
        for     i in range(numdivx):
            for j in range(numdivy):
                mesh.append([nodes[0][i], nodes[0][i+1], nodes[1][j], nodes[1][j+1]])
        return nodes, mesh
    
    options           = {'cylinderTMz': get_mesh_1d_cylinder,
                         'cylinderTEz': get_mesh_1d_cylinder,
                         'rod'        : get_mesh_1d_rod     ,
                         'plate'      : get_mesh_2d_plate    }
    
    get_mesh_function = options[params[1]['name']]
    return get_mesh_function()

def assemble_matrix_1d_cylinder(A,G,elements,params):
    def integrand_cylinderTMz(x,y):
        freq   = params[1]['freq'  ]
        radius = params[1]['radius']
        k      = 2*np.pi*freq*np.sqrt(params[2][1]*params[2][0])
        eta    =              np.sqrt(params[2][1]/params[2][0])
        return (k*eta/4)*sp.special.hankel2(0,np.sqrt(2)*k*radius*np.sqrt(1-np.cos(y-x)))
    def integrand_cylinderTEz(x,y):
        freq   = params[1]['freq'  ]
        radius = params[1]['radius']
        k      = 2*np.pi*freq*np.sqrt(params[2][1]*params[2][0])
        eta    =              np.sqrt(params[2][1]/params[2][0])
        return (1j*k/4)*sp.special.hankel2(1,np.sqrt(2)*k*radius*np.sqrt(1-np.cos(y-x)))*(-1/np.sqrt(2))*np.sqrt(1-np.cos(y-x))
    def forcing_function_cylinderTMz(x):
        freq   = params[1]['freq'     ]
        k      = 2*np.pi*freq*np.sqrt(params[2][1]*params[2][0])
        angle  = params[1]['angle_deg']
        E0     = params[1]['amplitude']      
        return E0*np.exp(-1j*k*np.cos((np.pi/180)*angle-x))
    def forcing_function_cylinderTEz(x):
        freq   = params[1]['freq'     ]
        k      = 2*np.pi*freq*np.sqrt(params[2][1]*params[2][0])
        eta    =              np.sqrt(params[2][1]/params[2][0])
        angle  = params[1]['angle_deg']
        E0     = params[1]['amplitude']
        return -(1/eta)*E0*np.exp(-1j*k*np.cos((np.pi/180)*angle-x))
    def self_term_cylinderTMz(element):
        freq   = params[1]['freq'  ]
        radius = params[1]['radius']
        k      = 2*np.pi*freq*np.sqrt(params[2][1]*params[2][0])
        eta    =              np.sqrt(params[2][1]/params[2][0])
        delta  = element[1] - element[0]
        return (eta*k/4)*delta*(1+1j*((2/np.pi)*(1+(1/288)*np.power(delta,2) - np.log((1.781*k*radius/4)*delta))))
    def self_term_cylinderTEz(element):
        return 1/2
    def get_obp_1d(element):
        return  0.5 * (element[1] + element[0])
    options_integrand = {'cylinderTMz': integrand_cylinderTMz,
                         'cylinderTEz': integrand_cylinderTEz }
    options_force     = {'cylinderTMz': forcing_function_cylinderTMz,
                         'cylinderTEz': forcing_function_cylinderTEz }
    options_self_term = {'cylinderTMz': self_term_cylinderTMz,
                         'cylinderTEz': self_term_cylinderTEz }
    integrand         = options_integrand[params[1]['name']]
    forcing_function  = options_force    [params[1]['name']]
    self_term         = options_self_term[params[1]['name']]
    for     i,element in enumerate(elements):
        observation_point = get_obp_1d(element)
        G[i]              = forcing_function(observation_point)
        for j,element in enumerate(elements):
            if j == i:
                A[i,j]                         = self_term(element)
            else:
                integrand_at_observation_point = lambda y: integrand(observation_point,y)
                A[i,j], _                      = integrate.quad(integrand_at_observation_point,element[0],element[1], complex_func = True)

def assemble_matrix_1d_rod(A,G,elements,params):
    def integrand_rod(x,y):
        h = 1e-3 
        return (1/(4*np.pi*params[2][0]))*(1/np.sqrt(np.power(x-y,2)+np.power(h,2)))
    def forcing_function_rod(x):
        return params[1]['amplitude']
    def get_obp_1d(element):
        return  0.5 * (element[1] + element[0])
    for     i,element in enumerate(elements):
        observation_point = get_obp_1d(element)
        G[i]              = forcing_function_rod(observation_point)
        for j,element in enumerate(elements):
            integrand_at_observation_point = lambda y: integrand_rod(observation_point,y)
            A[i,j], _                      = integrate.quad(integrand_at_observation_point,element[0],element[1])
                
def assemble_matrix_2d(A,G,elements,params):
    def integrand_plate(Xx,Xy,Yx,Yy):
        return (1/(4*np.pi*params[2][0]))*(1/np.sqrt(np.power(Xx-Yx,2)+np.power(Xy-Yy,2)))
    def forcing_function_plate(x):
        return params[1]['amplitude']
    def self_term_plate(element):
        delta = element[1] - element[0]
        return (1/(4*np.pi*params[2][0]))*2*delta*np.log((np.sqrt(2)+1)/(np.sqrt(2)-1))
    def get_obp_2d(element):
        return [0.5 * (element[1] + element[0]), 0.5 * (element[3] + element[2])  ]
    options_integrand = {'plate': integrand_plate       }
    options_force     = {'plate': forcing_function_plate}
    options_self_term = {'plate': self_term_plate       }
    integrand         = options_integrand[params[1]['name']]
    forcing_function  = options_force    [params[1]['name']]
    self_term         = options_self_term[params[1]['name']]
    for     i,element in enumerate(elements):
        observation_point = get_obp_2d(element)
        G[i]              = forcing_function(observation_point)
        for j,element in enumerate(elements):
            if j == i:
                A[i,j]                         = self_term(element)
            else:
                integrand_at_observation_point = lambda Yx,Yy: integrand(*observation_point,Yx,Yy)
                A[i,j], _                      = integrate.nquad(integrand_at_observation_point, [element[:2],element[2:]])

def plotter_1d_cylinder(params,paths,elements,J):
    def analytic(X,params):
        func_TMz = lambda n,x: np.power(1j,-n)*(1/sp.special.hankel2(n,k*radius))*np.exp(1j*n*x)        
        func_TEz = lambda n,x: np.power(1j,-n)*(2/(sp.special.hankel2(n-1,k*radius)-sp.special.hankel2(n+1,k*radius)))*np.exp(1j*n*x)
        options  = {'cylinderTMz': func_TMz,
                    'cylinderTEz': func_TEz }
        func     = options[params[1]['name']]
        size     = 25
        freq     = params[1]['freq'     ]
        radius   = params[1]['radius'   ]
        k        = 2*np.pi*freq*np.sqrt(params[2][1]*params[2][0]) 
        eta      =              np.sqrt(params[2][1]/params[2][0])
        E0       = params[1]['amplitude']
        A        = (2*E0)/(np.pi*k*eta*radius)       
        solution = []
        for x in X:
            func_local   = lambda n: func(n,x)
            solution_sum = [func_local(n) for n in range(-size, size + 1)]
            solution.append(A*sum(solution_sum))
        return solution
    def get_obp_1d(element):
        return 0.5 * (element[1] + element[0])
    from matplotlib import pyplot as plt
    size_base          = 8
    fileformat         = 'png'
    filename           = os.path.join(paths[0],'data' + '.' + fileformat)
    fig, ax            = plt.subplots(figsize=(size_base,size_base))
    observation_points = [get_obp_1d(element) for element in elements]
    analytic_J         = analytic(observation_points,params)
    plt.plot([x*180/np.pi for x in observation_points], np.abs(J)         /1e-3, linestyle = '-' , linewidth = 2, color = 'b', label = 'Numeric' )
    plt.plot([x*180/np.pi for x in observation_points], np.abs(analytic_J)/1e-3, linestyle = '--', linewidth = 2, color = 'r', label = 'Analytic')
    plt.title (params[1]['name'     ])
    plt.xlabel(params[1]['plot_ax_x'])
    plt.ylabel(params[1]['plot_ax_y'])
    plt.legend()
    fig.savefig(filename, format = fileformat)
    plt.close(fig)

def plotter_1d_rod(params,paths,elements,v):
    def get_obp_1d(element):
        return 0.5 * (element[1] + element[0])
    from matplotlib import pyplot as plt
    size_base          = 8
    fileformat         = 'png'
    filename           = os.path.join(paths[0],'data' + '.' + fileformat)
    fig, ax            = plt.subplots(figsize=(size_base,size_base))
    observation_points = [get_obp_1d(element) for element in elements]
    plt.plot(observation_points, np.real(v)/1e-12, linewidth = 2)
    plt.title (params[1]['name'     ])
    plt.xlabel(params[1]['plot_ax_x'])
    plt.ylabel(params[1]['plot_ax_y'])
    fig.savefig(filename, format = fileformat)
    plt.close(fig)

def plotter_2d_plate(params,paths,elements,v):
    from matplotlib import pyplot as plt
    size_base  = 8
    cmap       = 'jet' # viridis or # plasma or # inferno or # magma or # cividis
    fileformat = 'png'
    filename   = os.path.join(paths[0],'data' + '.' + fileformat)
    fig, ax    = plt.subplots(figsize = (size_base, params[1]['ratio']*size_base))
    fig.subplots_adjust(left = 0, bottom = 0, right = 1, top = 1, wspace = 0, hspace = 0)
    ax.axis('off')
    v          = np.reshape  (np.real(v),[params[0][0],-1])
    v          = np.transpose(v, [1,0])
    ax.imshow (v, cmap = cmap, interpolation = 'bilinear') # 'bicubic' # 'bilinear'
    fig.savefig(filename, format = fileformat, transparent = True)
    plt.close(fig)

def initialize_run():
    # params[0][0]: number of divisions
    # params[0][1]: problem type
    # params[1][*]: dictionay containing structure information
    # params[2][0]: FREE SPACE PERMITTIVITY
    # params[2][1]: FREE SPACE PERMEABILITY
    import argparse
    import shutil
    parser        = argparse.ArgumentParser()
    parser.add_argument('-p', type = str  , required = True)
    parser.add_argument('-v', type = str  , required = True)
    parser.add_argument('-n', type = int  , default  = 100 )
    args          = parser.parse_args()
    structure     = rJSON(args.p + '.json')
    params        = [[args.n,args.p          ],
                     structure                ,
                     [8.85e-12, 4*np.pi*1e-7 ] ]
    paths         = [os.path.join('..','experiments',args.v)]
    assembler_opt = {'cylinderTMz' : assemble_matrix_1d_cylinder,
                     'cylinderTEz' : assemble_matrix_1d_cylinder,
                     'rod'         : assemble_matrix_1d_rod     ,
                     'plate'       : assemble_matrix_2d          }
    plotter_opt   = {'cylinderTMz' : plotter_1d_cylinder,
                     'cylinderTEz' : plotter_1d_cylinder,
                     'rod'         : plotter_1d_rod     ,
                     'plate'       : plotter_2d_plate    }
    shutil.rmtree(paths[0], ignore_errors = True)
    for path in paths:
        os.makedirs(path)
    return params, paths, [assembler_opt,plotter_opt]

def main():
    params, paths, options = initialize_run()
    
    nodes, elements        = get_mesh(params)
    
    A                      = np.zeros((len(elements),len(elements)), dtype = np.cdouble)
    G                      = np.zeros((len(elements),             ), dtype = np.cdouble)
    
    assemble_matrix        = options[0][params[1]['name']]
    assemble_matrix(A,G,elements,params)
    
    J                      = np.linalg.solve(A,G)
    
    plotter                = options[1][params[1]['name']]
    plotter(params,paths,elements,J)
    
    print('Finished!')

if __name__ == "__main__":
    main()
