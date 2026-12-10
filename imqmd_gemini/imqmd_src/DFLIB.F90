! *
! **********************************************************************************
! *                                                                                *
! * INTEL CORPORATION                                                              *
! * Copyright 2003-2007 Intel Corporation All Rights Reserved.                     *
! *                                                                                *
! * Portions Copyright 1985-2002, Hewlett-Packard Corporation. All Rights          *
! * Reserved.                                                                      *
! *                                                                                *
! * The source code contained or described herein and all documents related to     *
! * the source code ("Material") are owned by Intel Corporation or its suppliers   *
! * or licensors. Title to the Material remains with Intel Corporation or its      *
! * suppliers and licensors. The Material contains trade secrets and proprietary   *
! * and confidential information of Intel or its suppliers and licensors. The      *
! * Material is protected by worldwide copyright and trade secret laws and         *
! * treaty provisions. No part of the Material may be used, copied, reproduced,    *
! * modified, published, uploaded, posted, transmitted, distributed, or            *
! * disclosed in any way without Intel’s prior express written permission.         *
! *                                                                                *
! * No license under any patent, copyright, trade secret or other intellectual     *
! * property right is granted to or conferred upon you by disclosure or delivery   *
! * of the Materials, either expressly, by implication, inducement, estoppel or    *
! * otherwise. Any license under such intellectual property rights must be         *
! * express and approved by Intel in writing.                                      *
! *                                                                                *
! **********************************************************************************
! *

MODULE dflib

use ifqwin
use ifcore
use ifport, only : &
    SIGNALQQ, RAISEQQ, LCWRQQ, SCWRQQ, SSWRQQ, SETCONTROLFPQQ, GETCONTROLFPQQ, GETSTATUSFPQQ, &
    CLEARSTATUSFPQQ, GETTIM, SETTIM, GETDAT, SETDAT, RANDOM, SEED, RUNQQ, SYSTEMQQ, &
    GETDRIVESIZEQQ, GETDRIVESQQ, GETDRIVEDIRQQ, CHANGEDRIVEQQ, CHANGEDIRQQ, MAKEDIRQQ, &
    DELDIRQQ, FULLPATHQQ, SPLITPATHQQ, GETFILEINFOQQ, SETFILETIMEQQ, SETFILEACCESSQQ, &
    DELFILESQQ, RENAMEFILEQQ, FINDFILEQQ, PACKTIMEQQ, UNPACKTIMEQQ, GETLASTERRORQQ, &
    SETERRORMODEQQ, GETENVQQ, SETENVQQ, SLEEPQQ, BEEPQQ, SORTQQ, BSEARCHQQ, &
    SIG$ERR, SIG$NSIG, SIG$INT, SIG$ILL, SIG$FPE, SIG$SEGV, SIG$TERM, SIG$USR1, &
    SIG$USR2, SIG$USR3, SIG$BREAK, SIG$ABORT, FPE$INVALID, FPE$DENORMAL, FPE$ZERODIVIDE, &
    FPE$OVERFLOW, FPE$UNDERFLOW, FPE$INEXACT, FPE$UNEMULATED, FPE$SQRTNEG, FPE$STACKOVERFLOW, &
    FPE$STACKUNDERFLOW, FPE$EXPLICITGEN, FPCW$MCW_EM, FPCW$INEXACT, FPCW$UNDERFLOW, &
    FPCW$OVERFLOW, FPCW$ZERODIVIDE, FPCW$INVALID, FPCW$DENORMAL, FPCW$MCW_PC, FPCW$64, &
    FPCW$53, FPCW$24, FPCW$MCW_IC, FPCW$AFFINE, FPCW$PROJECTIVE, FPCW$MCW_RC, FPCW$NEAR, &
    FPCW$DOWN, FPCW$UP, FPCW$CHOP, FPSW$MSW_EM, FPSW$INVALID, FPSW$DENORMAL, FPSW$ZERODIVIDE, &
    FPSW$OVERFLOW, FPSW$UNDERFLOW, FPSW$INEXACT, FILE$CURDRIVE, FILE$MAXNAME, $MAXPATH, &
    FILE$INFO, FILE$NORMAL, FILE$READONLY, FILE$HIDDEN, FILE$SYSTEM, FILE$VOLUME, FILE$DIR, &
    FILE$ARCHIVE, FILE$FIRST, FILE$LAST, FILE$ERROR, FILE$INVALID, FILE$CURTIME, &
    ERR$ZERO, ERR$PERM, ERR$NOENT, ERR$SRCH, ERR$INTR, ERR$IO, ERR$NXIO, ERR$2BIG, &
    ERR$NOEXEC, ERR$BADF, ERR$CHILD, ERR$AGAIN, ERR$NOMEM, ERR$ACCES, ERR$FAULT, ERR$NOTBLK, &
    ERR$BUSY, ERR$EXIST, ERR$XDEV, ERR$NODEV, ERR$NOTDIR, ERR$ISDIR, ERR$INVAL, ERR$NFILE, &
    ERR$MFILE, ERR$NOTTY, ERR$TXTBSY, ERR$FBIG, ERR$NOSPC, ERR$SPIPE, ERR$ROFS, ERR$MLINK, &
    ERR$PIPE, ERR$DOM, ERR$RANGE, ERR$UCLEAN, ERR$DEADLOCK, ERR$HARDPROMPT, ERR$HARDFAIL, &
    SRT$REAL4, SRT$REAL8, SRT$INTEGER1, SRT$INTEGER2, SRT$INTEGER4, &
    SPORT_CONNECT, SPORT_RELEASE, SPORT_GET_HANDLE, SPORT_GET_STATE, SPORT_SET_STATE, &
    SPORT_SHOW_STATE, SPORT_GET_TIMEOUTS, SPORT_SET_TIMEOUTS, SPORT_SPECIAL_FUNC, &
    SPORT_WRITE_DATA, SPORT_WRITE_LINE, SPORT_READ_DATA, SPORT_READ_LINE, SPORT_PEEK_DATA, &
    SPORT_PEEK_LINE, SPORT_PURGE, SPORT_CANCEL_IO

END MODULE dflib
