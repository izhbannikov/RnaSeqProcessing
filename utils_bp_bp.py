#!/usr/bin/python

import sys, os
import subprocess
from subprocess import call
import gzip
import shutil
import io
import errno
import json


def clip_string(s, args):    
    if args.prefix_to_clip != None:
        clipped = remove_symbols_upto(s, args.prefix_to_clip)
    if args.suffix_to_clip != None:
        clipped = remove_suffix_from(s, args.suffix_to_clip)
    return(clipped)


def cleanup(garbage, logger) :
    """ Removes unnecessasry temporary files """
    for item in garbage:
        if os.path.exists(item):
            call(['rm', item])


def gunzip(fin, fout):
    """ Unzips the file with provided filename using gunzip program.
        Input: fin (full file path) to unzip).
        Input: fout (full file path) - ouput file name.
        Return: None.
    """
    
    #call(['gunzip', '-c', fin, '>', fout])    
    
    
    with gzip.open(fin, 'rb') as f_in:
        with open(fout, 'wb') as f_out:
            shutil.copyfileobj(f_in, f_out)
    
    #with open(fout, 'wb') as f_out:
    #    gz = gzip.open(fin, 'rb')
    #    f = io.BufferedReader(gz)
    #    for line in f:
    #        f_out.write(line + '\n')
    #    gz.close()
    #f_out.close()
    
def compress_gzip(fin):
    """ GZips the file with provided filename using gunzip program.
        Input: fin (full file path) to gzip).
        Return: None.
    """
    with open(fin, 'rb') as f_in, gzip.open(fin + '.gz', 'wb') as f_out:
        shutil.copyfileobj(f_in, f_out)
    
def mkdir_p(path):
    try:
        os.makedirs(path)
    except OSError as exc:  # Python >2.5
        if exc.errno == errno.EEXIST and os.path.isdir(path):
            pass
        else:
            raise


def silentremove(filename):
    """ Removes the file """
    try:
        os.remove(filename)
    except OSError as e: # this would be "except OSError, e:" before Python 2.6
        if e.errno != errno.ENOENT: # errno.ENOENT = no such file or directory
            raise # re-raise exception if a different error occurred
            
            
def copyanything(src, dst):
    """ Copies a file or directory """
    try:
        shutil.copytree(src, dst)
    except OSError as exc: # python >2.5
        if exc.errno == errno.ENOTDIR:
            shutil.copy(src, dst)
        else: raise

def removeanything(src):
    """ Removes a file or directory """
    try:
        shutil.rmtree(src)
    except OSError as e: # python >2.5
        if e.errno == errno.ENOTDIR or e.errno == errno.ENOENT:
            try :
                shutil.remove(src)
            except OSError as e:
                if e.errno != errno.ENOENT: # errno.ENOENT = no such file or directory
                    raise
            
        else: raise
        
def remove_prefix(text, prefix):
    """ Rmoves prefix from given text string """
    if text.startswith(prefix):
        return text[len(prefix):]
    return text  # or whatever
    
def remove_symbols_upto(text, prefix):
    """ Rmoves symbols from given text string from 0 to given pattern position"""
    pos = text.find(prefix)
    if pos != -1:
        return text[pos:]
    else :
        return text # or whatever

    
def remove_suffix(text, suffix):
    """ Rmoves prefix from given text string """
    if text.endswith(suffix):
        return text[:-len(suffix)]
    return text  # or whatever
    
def remove_suffix_from(text, suffix):
    """ Rmoves suffix from given text string to the end"""
    for s in suffix:
        pos = text.find(s)
        if pos != -1:
            return text[:pos]
            
    return text
    
    
    
def writeJSON(args, path):
    """ Writes input parameters to JSON file """
    data = vars(args)
    json.dump(data, open(path + "/rnaseq.json", 'w'))
    
    
    
def fname_wo_ext(path) :
    """ Extracts file name without extension from a given path"""
    return os.path.splitext(os.path.basename(path))[0]

