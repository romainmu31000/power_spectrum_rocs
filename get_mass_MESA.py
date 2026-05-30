import subprocess

subprocess.run(['cd','/dev/shm/'])
print(subprocess.run(['realpath','.'])) 