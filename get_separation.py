import platform
def get_separation():
    #checking os for the path 
    exploitation_sys = platform.system()#maybe stock this value somewhere you can grab it without having to test everytime -> dans glo_para_Lv0 demander a yixiao
    if exploitation_sys == 'Windows': return r'\\'
    return r'/'
    