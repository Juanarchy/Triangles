import os
from backend import np

import filesave as fs
import triangles as tri
import overlap as ov
import cases as tst
from grids import nested_grid

#TO-DO: options->argument parser shit
def_options={"nxny":[1,1],
         "folder":"equi_test",
         "Tmax":0.07,
         "tol_dry":0.000001,
         "g":1,
         "manning":0,
         "CFL":0.25,
         "dt_save":0.01,
         "bconds":["wall","wall","wall","wall"], #left,right,top,bottom (west, east, north, south)
         "divisions":0,
         "triangles":"equilateral",
         "test":"circular_dambreak_parabolic"}


def execute(options):
    """
    Executes the mesh generation process based on the provided options.
    
    Args:
        options (dict): Dictionary containing simulation parameters:
            - nxny (list, optional): [nx, ny] - Number of elements in x and y directions.
            - dxdy (list, optional): [dx, dy] - Grid spacing in x and y directions. (Alternative to nxny).
            - folder (str): Output folder name
            - Tmax (float): Maximum simulation time
            - tol_dry (float): Tolerance for dry zones
            - g (float): Gravity acceleration
            - manning (float): Manning's roughness coefficient
            - CFL (float): CFL condition number
            - dt_save (float): Time step for saving results
            - bconds (list): Boundary conditions ["left", "right", "top", "bottom"]
            - divisions (int): Number of successive grid refinements
            - triangles (str): "equilateral" or "rectangular"
            - test (str): Test case name from tests.py
    """
    #find required options not given and default them
    for key in def_options.keys():
        if key not in options.keys():
            print("[WARNING] required option '"+key+"' not given! Using default of "+str(def_options[key])+"instead...")
            options[key]=def_options[key]

    #get case function from input
    mybench = getattr(tst,options["test"])

    #get path to save files
    folder_path = os.path.join(os.path.abspath(options["abspath"]), options["folder"])

    #get node coords, bathymetry, velocities, and water level
    x,y,B,HUHV,W,oldmesh=mybench(options)

    #Logic to choose correct assembly function
    if options["triangles"].lower() in "rectangular":
        from triangles import rectriangles as assembly
    else:
        from triangles import eqtriangles as assembly

    if type(oldmesh) is dict:
        meshtype = assembly
        assembly=tri.geo_join(meshtype)

    nodes, neighs, neighsides, ghosts, newmesh, ni, left_indices, right_indices, top_indices, bottom_indices = assembly(oldmesh,options["bconds"])

    if type(oldmesh) is not dict:
        newB=np.mean(B[nodes[ghosts[:,1]]],axis=1)
        newW=np.mean(W[nodes[ghosts[:,1]]],axis=1)
        newHUHV=np.mean(HUHV[nodes[ghosts[:,1]]],axis=1)

        B=np.hstack((B,newB))
        W=np.hstack((W,newW))
        HUHV=np.vstack((HUHV,newHUHV))
    else:
        B = B(newmesh[:,0],newmesh[:,1])
        W = W(newmesh[:,0],newmesh[:,1])
        HUHV = HUHV(newmesh[:,0],newmesh[:,1])

        B[nodes[ghosts[:,0]]]=np.hstack((np.mean(B[nodes[ghosts[:,1]]],axis=1)[:,None],np.mean(B[nodes[ghosts[:,1]]],axis=1)[:,None],np.mean(B[nodes[ghosts[:,1]]],axis=1)[:,None]))
        W[nodes[ghosts[:,0]]]=np.hstack((np.mean(W[nodes[ghosts[:,1]]],axis=1)[:,None],np.mean(W[nodes[ghosts[:,1]]],axis=1)[:,None],np.mean(W[nodes[ghosts[:,1]]],axis=1)[:,None]))
        HUHV[:,0][nodes[ghosts[:,0]]]=np.hstack((np.mean(HUHV[:,0][nodes[ghosts[:,1]]],axis=1)[:,None],np.mean(HUHV[:,0][nodes[ghosts[:,1]]],axis=1)[:,None],np.mean(HUHV[:,0][nodes[ghosts[:,1]]],axis=1)[:,None]))
        HUHV[:,1][nodes[ghosts[:,0]]]=np.hstack((np.mean(HUHV[:,1][nodes[ghosts[:,1]]],axis=1)[:,None],np.mean(HUHV[:,1][nodes[ghosts[:,1]]],axis=1)[:,None],np.mean(HUHV[:,1][nodes[ghosts[:,1]]],axis=1)[:,None]))

    fs.save_all(folder_path,B,options,HUHV,neighs,neighsides,nodes,ghosts,newmesh,W)

    if options["divisions"]>0:
        these_indices=np.array(range(ni))
        if options["triangles"].lower() in "rectangular":
            ref_indices=ov.itereta(options["divisions"],options["nxny"][0],options["nxny"][1],these_indices)[-1]
        elif options["triangles"].lower() in "equilateral":
            ref_indices=ov.iterdelta(options["divisions"],options["nxny"][0],options["nxny"][1],these_indices)[-1]
            delete_indices=np.hstack((top_indices,bottom_indices))
            ref_indices=np.delete(ref_indices,delete_indices,axis=0)
            these_indices=np.delete(these_indices,delete_indices,axis=0)
        indices=np.array([these_indices,ref_indices]).T
        fs.refplaces(folder_path,indices)
        print("Saved indices of elements in reference grid to compare! Reference grid is "+str(4**(options["divisions"]))+" times larger.")

    print("Finished grid with "+str(len(nodes))+" elements, and "+str(len(newmesh))+" nodes!")

    if options["divisions"]>0:
        for i in range(1,options["divisions"]+1):
            options["divisions"]-=1
            options["forced_mesh"]=nested_grid(nodes[:ghosts[0][0]],oldmesh,top_indices,bottom_indices)
            folder_path = os.path.join(os.path.abspath(options["abspath"]), options["folder"]+"_sub"+str(i))

            x,y,B,HUHV,W,oldmesh=mybench(options)

            nodes, neighs, neighsides, ghosts, newmesh, ni, left_indices, right_indices, top_indices, bottom_indices = assembly(oldmesh,options["bconds"])

            newB=np.mean(B[nodes[ghosts[:,1]]],axis=1)
            newW=np.mean(W[nodes[ghosts[:,1]]],axis=1)
            newHUHV=np.mean(HUHV[nodes[ghosts[:,1]]],axis=1)

            B=np.hstack((B,newB))
            W=np.hstack((W,newW))
            HUHV=np.vstack((HUHV,newHUHV))

            fs.save_all(folder_path,B,options,HUHV,neighs,neighsides,nodes,ghosts,newmesh,W)

            if options["divisions"]>0:
                these_indices=np.array(range(ni))
                if options["triangles"].lower() in "rectangular":
                    ref_indices=ov.itereta(options["divisions"],options["nxny"][0]*2**i,options["nxny"][1]*2**i,these_indices)[-1]
                elif options["triangles"].lower() in "equilateral":
                    ref_indices=ov.iterdelta(options["divisions"],options["nxny"][0]*2**i,options["nxny"][1]*2**i,these_indices)[-1]
                    delete_indices=np.hstack((top_indices,bottom_indices))
                    ref_indices=np.delete(ref_indices,delete_indices,axis=0)
                    these_indices=np.delete(these_indices,delete_indices,axis=0)
                indices=np.array([these_indices,ref_indices]).T
                fs.refplaces(folder_path,indices)
                print("Saved indices of elements in reference grid to compare! Reference grid is "+str(4**(options["divisions"]))+" times larger.")
            
            print("Finished grid with "+str(len(nodes))+" elements, and "+str(len(newmesh))+" nodes!")

    print("PROGRAM ENDED CORRECTLY")

    return



#for method in ["RK3","FE","CFE"]:
#    nxny=35
#    for n in range(5):
#        options["folder"]="brysons_equilateral/brysonx_ne"+str(nxny)+method
#        options["nxny"]=[nxny,nxny]
#        options["divisions"]=4-n
#        execute(options)
#        nxny*=2