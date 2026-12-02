#!/usr/bin/python

import sys, os
import subprocess
from subprocess import call
import gzip
import shutil
import io
import errno
import json
import re
from typing import Optional, Dict, Any


def clip_string(s, args):    
    if args.prefix_to_clip != None:
        clipped = remove_symbols_upto(s, args.prefix_to_clip)
    if args.suffix_to_clip != None:
        #clipped = remove_suffix_from(s, args.suffix_to_clip)
        clipped = remove_suffix_from_re(s, args.suffix_to_clip)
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
    pos = text.find(suffix)
    if pos != -1:
        return text[:pos]
    else :
        return text

def remove_suffix_from_re(text, suffix):
    """ Rmoves suffix from given text string to the end"""
    pos = text.find(suffix)
    if pos != -1:
        return text[:pos]
    else :
        return text


def remove_suffix_from_re(text,pattern,*, group = None,ignore_case = False,multiline = False,dotall = False):
    """
    Find the first occurrence of `pattern` in `text`.

    Parameters
    ----------
    text : str
        The input text to search.
    pattern : str
        The regex pattern to search for.
    group : int | str | None, optional
        If provided, returns this capturing group's content in 'match'.
        Use 0 (or None) for the whole match. Supports named groups (str).
    ignore_case : bool, optional
        Case-insensitive match (re.IGNORECASE).
    multiline : bool, optional
        Make ^ and $ match the start/end of each line (re.MULTILINE).
    dotall : bool, optional
        Make '.' match newline as well (re.DOTALL).

    Returns
    -------
    dict | None
        On match, returns:
        {
            "match": str,          # matched text (whole or selected group)
            "span": (int, int),    # (start, end) in original text for that match/group
            "groups": tuple,       # all captured groups (if any)
            "named_groups": dict   # named groups (if any)
        }
        Returns None if no match is found.
    """
    flags = 0
    if ignore_case:
        flags |= re.IGNORECASE
    if multiline:
        flags |= re.MULTILINE
    if dotall:
        flags |= re.DOTALL

    m = re.search(pattern, text, flags)
    if not m:
        return None

    # Determine which piece to report as the primary "match"
    if group is None or group == 0:
        matched_text = m.group(0)
        start, end = m.span(0)
    else:
        matched_text = m.group(group)
        start, end = m.span(group)

    #return {
    #    "match": matched_text,
    #    "span": (start, end),
    #    "groups": m.groups(),
    #    "named_groups": m.groupdict()
    #}

    return text[:start]


    
    
def writeJSON(args, path):
    """ Writes input parameters to JSON file """
    data = vars(args)
    json.dump(data, open(path + "/rnaseq.json", "w"))
    
    
    
